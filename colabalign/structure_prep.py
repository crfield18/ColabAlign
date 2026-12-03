'''Prepare input structures (chain splitting, .cif conversion, filtering) for alignment.'''

import csv
import os
import shutil
import subprocess
import tarfile
import tempfile
import zipfile
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor, as_completed

from Bio.PDB import PDBParser, PDBIO
from tqdm.auto import tqdm as tqdm_auto

from .common import (
    AA_CODES, MIN_USALIGN_RESIDUES, content_hash, process_context, usalign_residue_names,
)


STRUCTURE_SUFFIXES = ('.pdb', '.cif')


def _is_structure_file(path: Path) -> bool:
    '''True for .pdb/.cif files (case-insensitive), ignoring macOS ._ resource forks.'''
    return (path.is_file() and path.suffix.lower() in STRUCTURE_SUFFIXES
            and not path.name.startswith('._'))


# Longest first so 'x.tar.gz' is matched as '.tar.gz', not '.gz'.
TAR_SUFFIXES = ('.tar.gz', '.tar.bz2', '.tar.xz', '.tgz', '.tbz2', '.txz', '.tar')
ARCHIVE_SUFFIXES = ('.zip',) + TAR_SUFFIXES


def _archive_suffix(path: Path):
    '''Return the (lower-case) archive suffix of path, or None if it is not an archive.'''
    name = path.name.lower()
    return next((sfx for sfx in ARCHIVE_SUFFIXES if name.endswith(sfx)), None)


def _is_archive(path: Path) -> bool:
    return path.is_file() and _archive_suffix(path) is not None


def _archive_stem(path: Path) -> str:
    ''''models.tar.gz' -> 'models' (Path.stem would give 'models.tar').'''
    return path.name[:len(path.name) - len(_archive_suffix(path))]


def _is_junk_member(name: str) -> bool:
    '''Skip macOS metadata (__MACOSX/, ._*) and hidden files bundled into archives.'''
    parts = Path(name).parts
    return any(part == '__MACOSX' or (part.startswith('.') and part not in ('.', '..'))
               for part in parts)


def _wanted_member(name: str) -> bool:
    return not _is_junk_member(name) and Path(name).suffix.lower() in STRUCTURE_SUFFIXES


def _unique_target(extract_dir: Path, stem: str) -> Path:
    target = extract_dir.joinpath(stem)
    counter = 1
    while target.exists():  # two archives with the same name from different folders
        target = extract_dir.joinpath(f'{stem}_{counter}')
        counter += 1
    target.mkdir(parents=True)
    return target


def _extract_zip_members(archive_path: Path, target: Path):
    '''Extract wanted zip members; returns [(extracted_path, member_name), ...].'''
    extracted = []
    with zipfile.ZipFile(archive_path) as archive:
        for member in archive.infolist():
            if member.is_dir() or not _wanted_member(member.filename):
                continue
            # ZipFile.extract sanitises absolute paths and '..' components
            extracted.append((Path(archive.extract(member, target)), member.filename))
    return extracted


def _extract_tar_members(archive_path: Path, target: Path):
    '''Extract wanted tar members; returns [(extracted_path, member_name), ...].'''
    extracted = []
    # 'r:*' auto-detects gzip/bzip2/xz/uncompressed.
    with tarfile.open(archive_path, 'r:*') as archive:
        for member in archive:
            # Regular files only: no symlinks, hardlinks or device files.
            if not member.isfile() or not _wanted_member(member.name):
                continue
            # The 'data' filter rejects absolute paths and '..' escapes
            # (raises tarfile.FilterError) and strips unsafe permissions.
            try:
                archive.extract(member, target, filter='data')
            except tarfile.FilterError as e:
                print(f'Skipping unsafe archive member {member.name}: {e}')
                continue
            extracted.append((target.joinpath(member.name), member.name))
    return extracted


def _extract_archive_members(archive_path: Path, extract_dir: Path):
    target = _unique_target(extract_dir, _archive_stem(archive_path))
    try:
        if _archive_suffix(archive_path) == '.zip':
            extracted = _extract_zip_members(archive_path, target)
        else:
            extracted = _extract_tar_members(archive_path, target)
    except (zipfile.BadZipFile, tarfile.TarError, EOFError, OSError) as e:
        print(f'Skipping unreadable archive {archive_path}: {e}')
        return []
    print(f'Extracted {len(extracted)} structure file(s) from {archive_path.name}.')
    return extracted


DUPLICATES_CSV_COLUMNS = (
    'input_file_name', 'input_file_path', 'name_in_colabalign', 'sha256', 'identical_to',
)


def _iter_candidates(input_paths, extract_dir: Path):
    '''
    Yield (working_path, original_name, original_path, is_colabalign_copy)
    for every structure file: loose files first (in input order, directories
    sorted), then the contents of archives in the order they were found.
    Archive members are reported as '<archive path>:<member path>'.
    '''
    loose, archives, seen_paths = [], [], set()

    def add(path: Path, bucket):
        resolved = path.resolve()
        if resolved in seen_paths:  # the same file given twice, e.g. -i dir dir/a.pdb
            return
        seen_paths.add(resolved)
        bucket.append(path)

    for user_input in input_paths:
        user_input = Path(user_input)
        if user_input.is_file():
            if _is_archive(user_input):
                add(user_input, archives)
            elif _is_structure_file(user_input):
                add(user_input, loose)
            else:
                print(f'Warning: skipping input {user_input}: not a .pdb/.cif file '
                      f'or a .zip/.tar archive.')
        elif user_input.is_dir():
            for f in sorted(user_input.iterdir()):
                if _is_archive(f) and not f.name.startswith('._'):
                    add(f, archives)
                elif _is_structure_file(f):
                    add(f, loose)
        else:
            print(f'Warning: input {user_input} does not exist and was skipped.')

    for path in loose:
        yield path, path.name, str(path.resolve()), False
    for archive_path in archives:
        for path, member in _extract_archive_members(archive_path, extract_dir):
            if _is_structure_file(path):
                yield path, Path(member).name, f'{archive_path.resolve()}:{member}', True


def collect_input_models(input_paths, extract_dir: Path):
    '''
    Collect .pdb/.cif files from a mix of files, directories and .zip/tar
    archives (given directly or found inside an input directory). Archive
    contents are extracted to extract_dir, which the caller can delete once
    structure preparation is complete.

    Output chain files are named <stem><chain>.pdb, so every input needs a
    unique stem (case-insensitive, so a.pdb and A.cif also clash). The first
    file with a given stem keeps its name; later ones get a working copy
    named <stem>_dup1, <stem>_dup2, ... Original files are never renamed:
    clashing loose files are copied into extract_dir, and clashing archive
    members are renamed in their extracted (temporary) copy. Apostrophes,
    tabs and line breaks in a stem are replaced with '_' the same way, since
    they do not survive the Newick tree and the cluster tables.

    Returns (model_list, duplicate_rows). duplicate_rows has one dict per
    file in every clashing group (including the one that kept its name),
    keyed by DUPLICATES_CSV_COLUMNS.
    '''
    taken = set()     # lower-case stems in use
    groups = {}       # lower-case stem (after replacing unsafe characters) -> [row, ...]
    model_list = []
    renamed_dir = None

    for path, orig_name, orig_path, is_copy in _iter_candidates(input_paths, extract_dir):
        stem = Path(orig_name).stem
        safe_stem = _safe_stem(stem)
        new_stem = _claim_unique_stem(safe_stem, taken)
        if new_stem != stem:
            new_name = f'{new_stem}{path.suffix}'
            if is_copy:
                path = path.rename(path.with_name(new_name))
            else:
                if renamed_dir is None:
                    renamed_dir = _unique_target(extract_dir, '_renamed_inputs')
                path = Path(shutil.copy2(path, renamed_dir.joinpath(new_name)))
            reason = 'Duplicate name' if new_stem != safe_stem else (
                'Name with an apostrophe, tab or line break')
            print(f'{reason}: {orig_path} will be aligned as {new_name}.')

        model_list.append(path)
        groups.setdefault(safe_stem.lower(), []).append({
            'input_file_name': orig_name,
            'input_file_path': orig_path,
            'name_in_colabalign': path.name,
            'sha256': content_hash(path),
            'identical_to': '',
        })

    duplicate_rows = []
    for rows in groups.values():
        if len(rows) > 1:
            _mark_identical(rows)
            duplicate_rows.extend(rows)
    return sorted(model_list), duplicate_rows


def _safe_stem(stem: str) -> str:
    '''Replace characters that do not survive the Newick tree (apostrophes:
    TreeCluster drops them from quoted labels) or the tab-separated cluster
    files (tabs, line breaks) with '_'.'''
    return ''.join('_' if c == "'" or (c.isspace() and c != ' ') else c for c in stem)


def _claim_unique_stem(stem: str, taken) -> str:
    '''Return stem, or stem_dup1, stem_dup2, ... (first one not in taken), and claim it.'''
    new_stem, counter = stem, 1
    while new_stem.lower() in taken:
        new_stem = f'{stem}_dup{counter}'
        counter += 1
    taken.add(new_stem.lower())
    return new_stem


def _mark_identical(rows):
    '''Fill identical_to with the first earlier row in the group that has the same sha256.'''
    first_with_hash = {}
    for row in rows:
        earlier = first_with_hash.setdefault(row['sha256'], row['name_in_colabalign'])
        if earlier != row['name_in_colabalign']:
            row['identical_to'] = earlier


def write_duplicates_csv(rows, csv_path: Path):
    '''Write the duplicate-name report (header only if there were no clashes).'''
    with open(csv_path, 'w', newline='', encoding='utf-8') as f:
        writer = csv.DictWriter(f, fieldnames=DUPLICATES_CSV_COLUMNS, lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def _run_beem(beem_path: Path, cif_file: Path, work_dir: Path):
    '''Run BeEM to convert a .cif file into per-chain .pdb files written to work_dir.'''
    cmd = [
        str(beem_path),
        cif_file.resolve().as_posix(),
        '-outfmt=2',
        f'-p={cif_file.stem}'
    ]
    result = subprocess.run(cmd, capture_output=True, cwd=work_dir, check=False)
    return result.stdout, result.stderr


# Private per-input working folders under models/ (removed when preparation ends).
_WORK_PREFIX = '.colabalign_prep_'


def _chain_label(chain_id: str) -> str:
    '''A chain ID as it appears in chain file names and labels: upper case, with
    a blank (or any character that is not a letter or digit) written as '_',
    which is also how US-align names a blank chain.'''
    chain_id = chain_id.upper()
    return chain_id if chain_id.isalnum() else '_'


def split_chains_to_pdb(work_dir: Path, model: Path):
    '''Split a native PDB file into one file per chain of its first model,
    using Biopython. Only the first model is used, as US-align itself reads
    only the first model of a file.

    Returns [(written path, wanted chain file name), ...] in chain order. The
    files get unique temporary names in work_dir; two chains can want the
    same name (e.g. chains a and A), which the caller resolves.'''
    structure = PDBParser(QUIET=True).get_structure(model.stem, model)
    first_model = next(iter(structure), None)
    if first_model is None:
        return []
    io = PDBIO()
    written = []
    for index, chain in enumerate(first_model):
        path = work_dir.joinpath(f'{index}.pdb')
        io.set_structure(chain)
        io.save(path.as_posix())
        written.append((path, f'{model.stem}{_chain_label(chain.get_id())}.pdb'))
    return written


def _chain_problem(path: Path):
    '''Why a chain file cannot be aligned, or None if it can.'''
    if path.stat().st_size == 0:
        return 'empty file'
    residues = usalign_residue_names(path)
    if not any(name in AA_CODES for name in residues):
        return 'no amino-acid residues'
    if len(residues) < MIN_USALIGN_RESIDUES:
        return (f'only {len(residues)} residue(s); US-align needs at least '
                f'{MIN_USALIGN_RESIDUES}')
    return None


def _prepare_one_model(beem_path: Path, models_path: Path, model: Path):
    '''
    Convert or split one input into single-chain PDB files, written to a new
    private folder under models_path. Runs inside a worker process.

    Never raises: returns (error_or_None, [(path, wanted name, problem), ...])
    in chain order, where problem is None for chains that can be aligned.
    '''
    work_dir = Path(tempfile.mkdtemp(prefix=_WORK_PREFIX, dir=models_path))
    try:
        if model.suffix.lower() == '.cif':
            # BeEM writes into its working directory, so each call gets its own.
            stdout, stderr = _run_beem(beem_path, model, work_dir)
            names = [item.strip() for item in stdout.decode(errors='ignore').split('\n')
                     if item.strip()]
            produced = [(work_dir.joinpath(name), Path(name).name) for name in names
                        if name.lower().endswith('.pdb') and work_dir.joinpath(name).is_file()]
            if not produced:
                return f'BeEM produced no output (stderr: {stderr.decode(errors="ignore")})', []
        else:
            produced = split_chains_to_pdb(work_dir, model)
        return None, [(path, name, _chain_problem(path)) for path, name in produced]
    except Exception as e:  # pylint: disable=broad-exception-caught
        # any failure (subprocess, parsing, etc.) is reported as a failed
        # model rather than crashing the whole run
        return f'{type(e).__name__}: {e}', []


def _claim_file_name(name: str, claimed) -> str:
    '''name, or name with _dup1, _dup2, ... before the suffix (case-insensitively
    unused in this run, so it is also safe on case-insensitive file systems).'''
    stem, suffix = Path(name).stem, Path(name).suffix
    candidate, counter = name, 1
    while candidate.lower() in claimed:
        candidate = f'{stem}_dup{counter}{suffix}'
        counter += 1
    claimed.add(candidate.lower())
    return candidate



def _convert_models(model_list, models_path: Path, beem_path: Path, cores: int):
    '''Run BeEM conversion / chain splitting for every input in a worker pool,
    one task per input. Returns [(error, chains)] in model_list order.'''
    results = [None] * len(model_list)
    total_bar = tqdm_auto(total=len(model_list), desc='Preparing structures',
                          unit=' structure', dynamic_ncols=True, leave=True)
    with ProcessPoolExecutor(max_workers=max(1, min(int(cores), len(model_list))),
                             mp_context=process_context()) as executor:
        futures = {executor.submit(_prepare_one_model, beem_path, models_path, model): index
                   for index, model in enumerate(model_list)}
        for future in as_completed(futures):
            index = futures[future]
            try:
                results[index] = future.result()
            except Exception as e:  # pylint: disable=broad-exception-caught
                # e.g. a crashed worker: lose this input only
                results[index] = (f'worker failed: {type(e).__name__}: {e}', [])
            total_bar.update(1)
    total_bar.close()
    return results


def prepare_models_with_chains(model_list, models_path: Path, beem_path: Path, mode: str,
                               cores: int = 1):
    '''
    Copy/convert input structures into single-chain PDB files under models_path.

    Chains that US-align cannot align (no amino-acid residues, or fewer than
    three residues) are skipped. With mode='first', only the first remaining
    chain of each input (in file order) is kept. Chain files are named
    <input stem><chain>.pdb; if two chains want the same name in one run, the
    later one (in input order, then chain order) gets a _dupN name, so names
    do not depend on which worker finishes first. A file of the same name left
    in models_path by an earlier run is overwritten; other files there are
    never read.

    Returns (the final list of PDB files to align, sorted by name,
    {input file name: [aligned chain labels]}), where a label is the chain file
    stem used in the score matrix, tree and clusters (e.g. ranked_0_dup1A).
    Inputs with no surviving chains map to [].
    '''
    print('Copying pdb files and converting .cif files to .pdb.')
    models_path = Path(models_path)
    # Working folders left by an interrupted run.
    for leftover in models_path.glob(f'{_WORK_PREFIX}*'):
        shutil.rmtree(leftover, ignore_errors=True)

    results = _convert_models(model_list, models_path, beem_path, cores)

    claimed, final_model_list, chains_by_input, failed = set(), [], {}, []
    for model, (error, chains) in zip(model_list, results):
        if error is not None:
            failed.append((model.name, error))
        for path, name, problem in chains:
            if problem is not None:
                print(f'Skipping {name} (from {model.name}): {problem}.')
        usable = [(path, name) for path, name, problem in chains if problem is None]
        if mode == 'first':
            usable = usable[:1]
        labels = []
        for path, name in usable:
            destination = models_path.joinpath(_claim_file_name(name, claimed))
            os.replace(path, destination)
            final_model_list.append(destination)
            labels.append(destination.stem)
        chains_by_input[model.name] = sorted(labels)

    for work_dir in models_path.glob(f'{_WORK_PREFIX}*'):
        shutil.rmtree(work_dir, ignore_errors=True)

    if failed:
        print(f'\n{len(failed)} input structure(s) failed during preparation and were skipped:')
        for name, err in failed:
            print(f'  {name}: {err}')
    return sorted(final_model_list), chains_by_input


def expand_duplicate_rows(rows, chains_by_input):
    '''
    Turn the per-file duplicate rows from collect_input_models() into one row
    per aligned chain, so name_in_colabalign matches the score matrix, tree
    and cluster labels (ranked_0_dup1A, ranked_0_dup1B, ...). identical_to
    points at the same chain of the earlier identical file. An input that
    produced no alignable chain keeps a single row with a blank
    name_in_colabalign.
    '''
    stem_of = {r['name_in_colabalign']: Path(r['name_in_colabalign']).stem for r in rows}
    expanded = []
    for row in rows:
        own_stem = stem_of[row['name_in_colabalign']]
        chains = chains_by_input.get(row['name_in_colabalign'], [])
        if not chains:
            expanded.append({**row, 'name_in_colabalign': '', 'identical_to': ''})
            continue
        earlier = row['identical_to']
        earlier_chains = set(chains_by_input.get(earlier, []))
        for label in chains:
            match = ''
            if earlier:
                candidate = stem_of[earlier] + label[len(own_stem):]
                match = candidate if candidate in earlier_chains else ''
            expanded.append({**row, 'name_in_colabalign': label, 'identical_to': match})
    return expanded
