'''Tests for sequence extraction and input discovery (including .zip inputs).'''

import zipfile

import pytest

from colabalign.common import count_residues, extract_sequence
import csv

from colabalign.structure_prep import (
    collect_input_models, write_duplicates_csv, DUPLICATES_CSV_COLUMNS,
    expand_duplicate_rows, prepare_models_with_chains,
)
from conftest import make_ca_trace, write_pdb


def test_hetatm_calcium_is_not_a_residue(tmp_path):
    xyz = make_ca_trace([('helix', 12)], seed=0)
    plain = write_pdb(tmp_path / 'plain.pdb', xyz, seed=1)
    with_ca = write_pdb(tmp_path / 'ca.pdb', xyz, seed=1, hetatm_calcium=True)
    assert extract_sequence(with_ca) == extract_sequence(plain)
    assert len(extract_sequence(plain)) == 12 and 'X' not in extract_sequence(plain)
    assert count_residues(with_ca) == 12


def test_mse_hetatm_is_kept(tmp_path):
    path = tmp_path / 'mse.pdb'
    path.write_text(
        'ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00  0.00           C\n'
        'HETATM    2  CA  MSE A   2       3.800   0.000   0.000  1.00  0.00           C\n'
        'END\n')
    assert len(extract_sequence(path)) == 2


def test_count_residues_minimum_one(tmp_path):
    path = tmp_path / 'empty.pdb'
    path.write_text('END\n')
    assert count_residues(path) == 1


def _zip(path, members):
    with zipfile.ZipFile(path, 'w') as z:
        for name, data in members.items():
            z.writestr(name, data)
    return path


def test_discover_mixed_inputs_and_zips(tmp_path):
    pdb = 'ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00  0.00           C\nEND\n'
    indir = tmp_path / 'in'
    indir.mkdir()
    (indir / 'ranked_0.pdb').write_text(pdb)
    (indir / 'notes.txt').write_text('x')
    (indir / '._ranked_0.pdb').write_text('resource fork')
    _zip(indir / 'runs.ZIP', {
        'run1/ranked_0.pdb': pdb,           # clashes with the loose file
        'run2/ranked_0.pdb': pdb,           # clashes with run1 as well
        'run2/model.CIF': 'data_x\n',
        '__MACOSX/run1/._ranked_0.pdb': 'junk',
        '.hidden/x.pdb': pdb,
        'readme.md': 'skip',
    })
    (indir / 'broken.zip').write_bytes(b'not a zip')
    loose = tmp_path / 'single.pdb'
    loose.write_text(pdb)

    models = collect_input_models([indir, loose, tmp_path / 'missing'], tmp_path / 'extract')[0]
    stems = sorted(m.stem.lower() for m in models)
    assert len(stems) == len(set(stems)) == 5
    assert {'ranked_0', 'single', 'model', 'ranked_0_dup1', 'ranked_0_dup2'} == set(stems)
    assert all(m.exists() for m in models)
    assert not any('__MACOSX' in str(m) or m.name.startswith('.') for m in models)


def test_zip_given_directly(tmp_path):
    z = _zip(tmp_path / 'structures.zip', {'a.pdb': 'END\n', 'b/c.cif': 'data_c\n'})
    models = collect_input_models([z], tmp_path / 'extract')[0]
    assert sorted(m.name for m in models) == ['a.pdb', 'c.cif']


def _tar(path, members, mode='w:gz'):
    import io
    import tarfile
    with tarfile.open(path, mode) as t:
        for name, data in members.items():
            raw = data.encode()
            info = tarfile.TarInfo(name)
            info.size = len(raw)
            t.addfile(info, io.BytesIO(raw))
    return path


@pytest.mark.parametrize('name,mode', [
    ('structures.tar.gz', 'w:gz'), ('structures.TGZ', 'w:gz'),
    ('structures.tar.bz2', 'w:bz2'), ('structures.tar.xz', 'w:xz'),
    ('structures.tar', 'w'),
])
def test_tar_given_directly(tmp_path, name, mode):
    t = _tar(tmp_path / name, {'a.pdb': 'END\n', 'b/c.cif': 'data_c\n',
                               '._a.pdb': 'junk', 'notes.txt': 'skip'}, mode)
    models = collect_input_models([t], tmp_path / 'extract')[0]
    assert sorted(m.name for m in models) == ['a.pdb', 'c.cif']
    # extracted under the full archive stem, not 'structures.tar'
    assert all((tmp_path / 'extract' / 'structures') in m.parents for m in models)


def test_tar_in_directory_dup_suffixes_clashes_and_skips_broken(tmp_path):
    pdb = 'ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00  0.00           C\nEND\n'
    indir = tmp_path / 'in'
    indir.mkdir()
    (indir / 'ranked_0.pdb').write_text(pdb)
    _tar(indir / 'runs.tar.gz', {'./run1/ranked_0.pdb': pdb, 'run2/ranked_0.pdb': pdb,
                                 '__MACOSX/run1/._ranked_0.pdb': 'junk'})
    (indir / 'broken.tar.gz').write_bytes(b'not a tarball')
    models = collect_input_models([indir], tmp_path / 'extract')[0]
    assert sorted(m.stem for m in models) == ['ranked_0', 'ranked_0_dup1', 'ranked_0_dup2']
    assert all(m.exists() for m in models)


def test_tar_rejects_path_traversal_and_links(tmp_path):
    import io
    import tarfile
    path = tmp_path / 'evil.tar.gz'
    with tarfile.open(path, 'w:gz') as t:
        for name in ('../escape.pdb', '/abs.pdb', 'ok.pdb'):
            info = tarfile.TarInfo(name)
            info.size = 4
            t.addfile(info, io.BytesIO(b'END\n'))
        link = tarfile.TarInfo('link.pdb')
        link.type, link.linkname = tarfile.SYMTYPE, '/etc/passwd'
        t.addfile(link)
    models = collect_input_models([path], tmp_path / 'extract')[0]
    assert [m.name for m in models] == ['ok.pdb']
    assert not (tmp_path / 'escape.pdb').exists()
    assert not any(p.is_symlink() for p in (tmp_path / 'extract').rglob('*'))


def _ca_chain(dx=0.0, chain='A', n=3):
    '''A short CA-only chain (US-align needs at least three residues).'''
    return ''.join(f'ATOM  {i:5d}  CA  ALA {chain}{i:4d}    '
                   f'{i * 3.8 + dx:8.3f}{0:8.3f}{0:8.3f}  1.00  0.00           C\n'
                   for i in range(1, n + 1))


PDB_A = _ca_chain() + 'END\n'
PDB_B = _ca_chain(dx=1.234) + 'END\n'


def test_loose_duplicates_get_dup_copies_and_originals_untouched(tmp_path):
    # Same byte size, different coordinates: the old size check treated these as one file.
    assert len(PDB_A) == len(PDB_B)
    for sub, text in (('A', PDB_A), ('B', PDB_B), ('C', PDB_A)):
        (tmp_path / sub).mkdir()
        (tmp_path / sub / 'ranked_0.pdb').write_text(text)
    before = {p: p.read_text() for p in tmp_path.rglob('*.pdb')}

    models, rows = collect_input_models(
        [tmp_path / 'A', tmp_path / 'B', tmp_path / 'C'], tmp_path / 'extract')

    assert sorted(m.name for m in models) == ['ranked_0.pdb', 'ranked_0_dup1.pdb',
                                              'ranked_0_dup2.pdb']
    # originals unchanged, copies hold the right contents
    assert {p: p.read_text() for p in before} == before
    by_name = {m.name: m for m in models}
    assert by_name['ranked_0.pdb'] == tmp_path / 'A' / 'ranked_0.pdb'
    assert by_name['ranked_0_dup1.pdb'].read_text() == PDB_B
    assert by_name['ranked_0_dup2.pdb'].read_text() == PDB_A
    assert all(tmp_path / 'extract' in by_name[n].parents
               for n in ('ranked_0_dup1.pdb', 'ranked_0_dup2.pdb'))

    assert [(r['input_file_path'], r['name_in_colabalign'], r['identical_to']) for r in rows] == [
        (str((tmp_path / 'A' / 'ranked_0.pdb').resolve()), 'ranked_0.pdb', ''),
        (str((tmp_path / 'B' / 'ranked_0.pdb').resolve()), 'ranked_0_dup1.pdb', ''),
        (str((tmp_path / 'C' / 'ranked_0.pdb').resolve()), 'ranked_0_dup2.pdb', 'ranked_0.pdb'),
    ]
    assert all(r['input_file_name'] == 'ranked_0.pdb' for r in rows)
    assert rows[0]['sha256'] == rows[2]['sha256'] != rows[1]['sha256']


def test_archive_duplicates_report_member_paths(tmp_path):
    (tmp_path / 'ranked_0.pdb').write_text(PDB_A)
    archive = _tar(tmp_path / 'runs.tar.gz', {'run1/ranked_0.pdb': PDB_B, 'run1/other.pdb': PDB_A})
    models, rows = collect_input_models([tmp_path / 'ranked_0.pdb', archive], tmp_path / 'extract')
    assert sorted(m.name for m in models) == ['other.pdb', 'ranked_0.pdb', 'ranked_0_dup1.pdb']
    assert [r['input_file_path'] for r in rows] == [
        str((tmp_path / 'ranked_0.pdb').resolve()), f'{archive.resolve()}:run1/ranked_0.pdb']
    assert 'other.pdb' not in {r['input_file_name'] for r in rows}  # no clash, not listed


def test_stem_clash_across_extensions_and_case(tmp_path):
    (tmp_path / 'model.pdb').write_text(PDB_A)
    (tmp_path / 'MODEL.cif').write_text('data_x\n')
    models, rows = collect_input_models([tmp_path], tmp_path / 'extract')
    assert sorted(m.name for m in models) == ['MODEL.cif', 'model_dup1.pdb']
    assert len(rows) == 2


def test_dup_suffix_skips_names_already_taken(tmp_path):
    for sub in 'AB':
        (tmp_path / sub).mkdir()
        (tmp_path / sub / 'x.pdb').write_text(PDB_A)
    (tmp_path / 'A' / 'x_dup1.pdb').write_text(PDB_B)  # a real input already called x_dup1
    models, _ = collect_input_models([tmp_path / 'A', tmp_path / 'B'], tmp_path / 'extract')
    assert sorted(m.name for m in models) == ['x.pdb', 'x_dup1.pdb', 'x_dup2.pdb']


def test_same_file_given_twice_is_not_a_duplicate(tmp_path):
    (tmp_path / 'a.pdb').write_text(PDB_A)
    models, rows = collect_input_models([tmp_path, tmp_path / 'a.pdb'], tmp_path / 'extract')
    assert [m.name for m in models] == ['a.pdb'] and rows == []


def test_write_duplicates_csv(tmp_path):
    for sub in 'AB':
        (tmp_path / sub).mkdir()
        (tmp_path / sub / 'x.pdb').write_text(PDB_A)
    _, rows = collect_input_models([tmp_path / 'A', tmp_path / 'B'], tmp_path / 'extract')
    write_duplicates_csv(rows, tmp_path / 'duplicates.csv')
    with open(tmp_path / 'duplicates.csv', newline='', encoding='utf-8') as f:
        reader = csv.DictReader(f)
        assert tuple(reader.fieldnames) == DUPLICATES_CSV_COLUMNS
        assert [r['name_in_colabalign'] for r in reader] == ['x.pdb', 'x_dup1.pdb']

    write_duplicates_csv([], tmp_path / 'empty.csv')
    assert (tmp_path / 'empty.csv').read_text().strip() == ','.join(DUPLICATES_CSV_COLUMNS)


@pytest.mark.parametrize('mode', ['first', 'all'])
def test_same_size_duplicates_survive_preparation(tmp_path, mode):
    for sub, text in (('A', PDB_A), ('B', PDB_B)):
        (tmp_path / sub).mkdir()
        (tmp_path / sub / 'ranked_0.pdb').write_text(text)
    models = collect_input_models([tmp_path / 'A', tmp_path / 'B'], tmp_path / 'extract')[0]
    out = tmp_path / 'models'
    out.mkdir()
    final, _ = prepare_models_with_chains(models, out, tmp_path / 'no_beem', mode, 1)
    assert sorted(p.name for p in final) == ['ranked_0A.pdb', 'ranked_0_dup1A.pdb']


def _two_chain_pdb(dx=0.0):
    lines = []
    for chain in 'AB':
        for i in range(1, 4):
            lines.append(f'ATOM  {i:5d}  CA  ALA {chain}{i:4d}    '
                         f'{i * 3.8 + dx:8.3f}{0:8.3f}{0:8.3f}  1.00  0.00           C')
        lines.append('TER')
    return '\n'.join(lines) + '\nEND\n'


@pytest.mark.parametrize('mode, expected', [
    ('all', [('ranked_0A', ''), ('ranked_0B', ''), ('ranked_0_dup1A', ''),
             ('ranked_0_dup1B', ''), ('ranked_0_dup2A', 'ranked_0A'),
             ('ranked_0_dup2B', 'ranked_0B')]),
    ('first', [('ranked_0A', ''), ('ranked_0_dup1A', ''), ('ranked_0_dup2A', 'ranked_0A')]),
])
def test_duplicate_rows_use_chain_labels_after_splitting(tmp_path, mode, expected):
    for sub, dx in (('r1', 0.0), ('r2', 1.0), ('r3', 0.0)):
        (tmp_path / sub).mkdir()
        (tmp_path / sub / 'ranked_0.pdb').write_text(_two_chain_pdb(dx))
    models, rows = collect_input_models(
        [tmp_path / 'r1', tmp_path / 'r2', tmp_path / 'r3'], tmp_path / 'extract')
    out = tmp_path / 'models'
    out.mkdir()
    final, chains = prepare_models_with_chains(models, out, tmp_path / 'no_beem', mode, 1)
    expanded = expand_duplicate_rows(rows, chains)
    assert [(r['name_in_colabalign'], r['identical_to']) for r in expanded] == expected
    assert {r['name_in_colabalign'] for r in expanded} == {p.stem for p in final}


def test_duplicate_row_without_chains_is_kept_blank():
    rows = [{'input_file_name': 'x.pdb', 'input_file_path': '/a/x.pdb',
             'name_in_colabalign': 'x.pdb', 'sha256': 'h', 'identical_to': ''},
            {'input_file_name': 'x.pdb', 'input_file_path': '/b/x.pdb',
             'name_in_colabalign': 'x_dup1.pdb', 'sha256': 'h', 'identical_to': 'x.pdb'}]
    expanded = expand_duplicate_rows(rows, {'x.pdb': ['xA'], 'x_dup1.pdb': []})
    assert [(r['name_in_colabalign'], r['identical_to']) for r in expanded] == [
        ('xA', ''), ('', '')]


# Chain splitting edge cases

def _prepare(tmp_path, inputs, mode='all', models=None):
    found, _ = collect_input_models(inputs, tmp_path / 'extract')
    out = models or tmp_path / 'models'
    out.mkdir(exist_ok=True)
    return prepare_models_with_chains(found, out, tmp_path / 'no_beem', mode, 2)


def test_blank_chain_id_is_labelled_underscore(tmp_path):
    (tmp_path / 'in').mkdir()
    (tmp_path / 'in' / 'model.pdb').write_text(_ca_chain(chain=' ', n=5) + 'END\n')
    final, chains = _prepare(tmp_path, [tmp_path / 'in'])
    assert [p.name for p in final] == ['model_.pdb']
    assert chains == {'model.pdb': ['model_']}


def test_only_the_first_model_is_split(tmp_path):
    (tmp_path / 'in').mkdir()
    text = ''.join(f'MODEL     {m:4d}\n' + _ca_chain(dx=m, n=4) + 'TER\n' + _ca_chain(dx=m, chain='B', n=4)
                   + 'ENDMDL\n' for m in (1, 2, 3))
    (tmp_path / 'in' / 'nmr.pdb').write_text(text + 'END\n')
    final, _ = _prepare(tmp_path, [tmp_path / 'in'])
    assert [p.name for p in final] == ['nmrA.pdb', 'nmrB.pdb']


def test_first_mode_keeps_the_first_chain_in_file_order(tmp_path):
    (tmp_path / 'in').mkdir()
    (tmp_path / 'in' / 'x.pdb').write_text(
        _ca_chain(chain='B', n=4) + 'TER\n' + _ca_chain(chain='A', dx=1, n=4) + 'END\n')
    final, chains = _prepare(tmp_path, [tmp_path / 'in'], mode='first')
    assert [p.name for p in final] == ['xB.pdb'] and chains == {'x.pdb': ['xB']}


def test_unalignable_chains_are_skipped(tmp_path, capsys):
    (tmp_path / 'in').mkdir()
    ligand = 'HETATM  100  CA  GLY C 901       0.000   0.000   0.000  1.00  0.00           C\n'
    (tmp_path / 'in' / 'x.pdb').write_text(
        _ca_chain(chain='A', n=6) + 'TER\n' + _ca_chain(chain='B', n=2) + 'TER\n' + ligand + 'END\n')
    final, _ = _prepare(tmp_path, [tmp_path / 'in'], mode='first')
    assert [p.name for p in final] == ['xA.pdb']
    final, _ = _prepare(tmp_path, [tmp_path / 'in'], mode='all', models=tmp_path / 'm2')
    assert [p.name for p in final] == ['xA.pdb']
    out = capsys.readouterr().out
    assert 'xB.pdb' in out and 'US-align needs at least 3' in out
    assert 'xC.pdb' in out and 'no amino-acid residues' in out


def test_chain_name_clash_within_one_input_gets_a_dup_name(tmp_path):
    (tmp_path / 'in').mkdir()
    (tmp_path / 'in' / 'x.pdb').write_text(
        _ca_chain(chain='a', n=4) + 'TER\n' + _ca_chain(chain='A', dx=2, n=4) + 'END\n')
    final, chains = _prepare(tmp_path, [tmp_path / 'in'])
    assert [p.name for p in final] == ['xA.pdb', 'xA_dup1.pdb']
    assert chains == {'x.pdb': ['xA', 'xA_dup1']}


def test_rerun_into_the_same_models_folder_uses_only_this_runs_files(tmp_path):
    first, second = tmp_path / 'run1', tmp_path / 'run2'
    for folder in (first, second):
        folder.mkdir()
    (first / 'keep.pdb').write_text(PDB_A)
    (first / 'gone.pdb').write_text(PDB_A)
    (second / 'keep.pdb').write_text(PDB_B)   # same name, new contents
    models = tmp_path / 'models'
    _prepare(tmp_path, [first], models=models)
    (models / '.colabalign_prep_leftover').mkdir()   # from an interrupted run
    final, _ = _prepare(tmp_path, [second], models=models)
    # the changed input replaces its old chain file instead of becoming keepA_dup1
    assert [p.name for p in final] == ['keepA.pdb']
    assert '   5.034' in (models / 'keepA.pdb').read_text()
    assert (models / 'goneA.pdb').exists()     # left alone, but not aligned
    assert not list(models.glob('.colabalign_prep_*'))


def test_unsafe_characters_in_names_are_replaced(tmp_path, capsys):
    (tmp_path / "5'-end.pdb").write_text(PDB_A)
    (tmp_path / 'tab\there.pdb').write_text(PDB_B)
    (tmp_path / 'with space.pdb').write_text(PDB_A)
    models, rows = collect_input_models([tmp_path], tmp_path / 'extract')
    assert sorted(m.name for m in models) == ['5_-end.pdb', 'tab_here.pdb', 'with space.pdb']
    assert rows == []
    assert "5'-end.pdb will be aligned as 5_-end.pdb" in capsys.readouterr().out
    # a replaced name that clashes with a real one is reported as a duplicate
    (tmp_path / '5_-end.pdb').write_text(PDB_B)
    models, rows = collect_input_models([tmp_path], tmp_path / 'extract2')
    assert {m.stem for m in models} >= {'5_-end', '5_-end_dup1'}
    assert sorted(r['input_file_name'] for r in rows) == ["5'-end.pdb", '5_-end.pdb']


def test_missing_and_unsupported_inputs_are_reported(tmp_path, capsys):
    (tmp_path / 'a.pdb').write_text(PDB_A)
    (tmp_path / 'notes.txt').write_text('x')
    models, _ = collect_input_models(
        [tmp_path / 'a.pdb', tmp_path / 'nope.pdb', tmp_path / 'notes.txt'], tmp_path / 'extract')
    assert [m.name for m in models] == ['a.pdb']
    out = capsys.readouterr().out
    assert 'nope.pdb does not exist' in out and 'skipping input' in out and 'notes.txt' in out
