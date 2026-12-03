'''Dendrogram construction, tree clustering, and per-cluster structural superposition.'''

import hashlib
import re
from pathlib import Path
from shutil import copy
import subprocess

import numpy as np
import pandas as pd

from .common import select_medoid
from .jit import njit
from .panel import format_threshold


# PDB coordinate records: x, y and z are columns 31-38, 39-46 and 47-54.
_COORD_RECORDS = ('ATOM  ', 'HETATM')


def transform_pdb_text(text: str, transform_matrix: np.ndarray) -> str:
    '''Apply a USalign transform (x' = t + U x) to every ATOM/HETATM record.

    Only the three coordinate fields are rewritten (as %8.3f, the PDB format),
    so every other record and column (alternate locations, B-factors,
    element symbols, TER/END lines) is kept exactly as written.'''
    lines = text.splitlines(keepends=True)
    rows = [i for i, line in enumerate(lines)
            if line.startswith(_COORD_RECORDS) and len(line.rstrip('\r\n')) >= 54]
    if not rows:
        return text
    xyz = np.array([(lines[i][30:38], lines[i][38:46], lines[i][46:54]) for i in rows],
                   dtype=np.float64)
    moved = xyz @ transform_matrix[:, 1:4].T + transform_matrix[:, 0]
    for i, (x, y, z) in zip(rows, moved.tolist()):
        coords = f'{x:8.3f}{y:8.3f}{z:8.3f}'
        if len(coords) != 24:
            raise ValueError(f'Superposed coordinates do not fit the PDB format: {coords}')
        lines[i] = lines[i][:30] + coords + lines[i][54:]
    return ''.join(lines)


def superpose_file(input_file: Path, output_file: Path, transform_matrix: np.ndarray) -> Path:
    '''Write input_file with every atom moved by a USalign transform matrix.'''
    transform_matrix = np.asarray(transform_matrix, dtype=np.float64)
    if transform_matrix.shape != (3, 4):
        raise ValueError(f'Expected a 3x4 [t | U] matrix, not {transform_matrix.shape}')
    text = Path(input_file).read_text(encoding='utf-8', errors='surrogateescape')
    Path(output_file).write_text(transform_pdb_text(text, transform_matrix),
                                 encoding='utf-8', errors='surrogateescape')
    return Path(output_file)


def _tree_key(distances_df: pd.DataFrame, names) -> str:
    '''Hash of exactly what the tree is built from: leaf names and rounded distances.'''
    digest = hashlib.sha256()
    digest.update('\n'.join(names).encode())
    digest.update(np.ascontiguousarray(distances_df.to_numpy(dtype=np.float64)).tobytes())
    return digest.hexdigest()


@njit
def _wpgma_merges(dist):
    '''The merge loop of Biopython's DistanceTreeConstructor.upgma, compiled.

    Clusters keep Biopython's list order: a merged cluster takes the place of
    the earlier of the two, and the later one is removed. Every pass scans the
    lower triangle row by row, and the last minimum found wins (Biopython
    compares with >=). The merged cluster's distance to every other cluster is
    the plain mean of the two sides (WPGMA). Returns, for each merge in order,
    the slots (matrix rows) holding the later and the earlier cluster, and the
    merge distance.'''
    n = dist.shape[0]
    d = dist.copy()
    order = np.arange(n)              # slot of each cluster, in list order
    pairs = np.empty((n - 1, 2), dtype=np.int64)
    merge_dist = np.empty(n - 1, dtype=np.float64)
    size = n
    for step in range(n - 1):
        min_i, min_j = 1, 0
        min_dist = d[order[1], order[0]]
        for i in range(1, size):
            row = order[i]
            for j in range(i):
                value = d[row, order[j]]
                if min_dist >= value:
                    min_dist = value
                    min_i = i
                    min_j = j
        slot_i, slot_j = order[min_i], order[min_j]
        for k in range(size):
            if k != min_i and k != min_j:  # pylint: disable=consider-using-in
                slot_k = order[k]
                value = (d[slot_i, slot_k] + d[slot_j, slot_k]) / 2
                d[slot_j, slot_k] = value
                d[slot_k, slot_j] = value
        for k in range(min_i, size - 1):
            order[k] = order[k + 1]
        size -= 1
        pairs[step, 0] = slot_i
        pairs[step, 1] = slot_j
        merge_dist[step] = min_dist
    return pairs, merge_dist


# Labels Biopython's Newick writer leaves unquoted (Bio.Phylo.NewickIO).
_UNQUOTED_LABEL = re.compile(r"[^\s\(\)\[\]\'\:\;\,]+")


def _newick_label(name):
    if name and _UNQUOTED_LABEL.fullmatch(name) is None:
        return "'%s'" % name.replace("'", "''")  # pylint: disable=consider-using-f-string
    return name


def wpgma_newick(distances: np.ndarray, names) -> str:
    '''Newick text of the tree Biopython's DistanceTreeConstructor.upgma builds
    from a symmetric distance matrix, as Bio.Phylo.write(tree, 'newick') writes it.

    Built without recursion, so very deep (ladder-like) trees are fine.'''
    names = list(names)
    n = len(names)
    if n < 2:
        raise ValueError('A dendrogram needs at least two structures.')
    pairs, merge_dist = _wpgma_merges(np.ascontiguousarray(distances, dtype=np.float64))

    labels = names + [f'Inner{k}' for k in range(1, n)]
    branch = [0.0] * (2 * n - 1)
    children = [None] * (2 * n - 1)
    node_in_slot = list(range(n))
    height = [0.0] * (2 * n - 1)
    for step, ((slot_i, slot_j), delta) in enumerate(zip(pairs.tolist(), merge_dist.tolist())):
        node, first, second = n + step, node_in_slot[slot_i], node_in_slot[slot_j]
        half = delta * 1.0 / 2
        # Same float operations as Biopython: child branch = delta/2 - child height,
        # node height = max(child height + child branch).
        branch[first] = half - height[first]
        branch[second] = half - height[second]
        height[node] = max(height[first] + branch[first], height[second] + branch[second])
        children[node] = (first, second)
        node_in_slot[slot_j] = node
    root = 2 * n - 2

    def info(node):
        # Biopython's format_branch_length default
        return ':' + '%1.8g' % (branch[node] or 0.0)  # pylint: disable=consider-using-f-string

    out, stack = [], [root]
    while stack:
        item = stack.pop()
        if isinstance(item, str):
            out.append(item)
        elif children[item] is None:
            out.append(_newick_label(labels[item]) + info(item))
        else:
            first, second = children[item]
            out.append('(')
            stack.extend((')' + _newick_label(labels[item]) + info(item), second, ',', first))
    return ''.join(out) + ';'


def grow_tree(tmmatrix: pd.DataFrame, model_list, results_path: Path):
    '''Build the average-linkage dendrogram from the TM-score matrix and write it
    as Newick (results/colabalign.tree).

    The tree is reused when results/colabalign.tree was built from the same
    names and distances.'''
    distances_df = 1.0000 - tmmatrix
    distances_df = distances_df.round(4)
    distances_df = distances_df.clip(lower=0.0000, upper=1.0000)

    names = [model.stem for model in model_list]
    tree_path = results_path.joinpath('colabalign.tree')
    key_path = results_path.joinpath('colabalign.tree.sha256')
    distances_df = distances_df.loc[names, names]
    key = _tree_key(distances_df, names)
    if tree_path.is_file() and key_path.is_file() and key_path.read_text().strip() == key:
        print(f'Reusing the existing dendrogram ({tree_path}): same structures and TM-scores.')
        return
    key_path.unlink(missing_ok=True)
    print('Generating structural dendrogram.')

    tree_path.write_text(wpgma_newick(distances_df.to_numpy(dtype=np.float64), names) + '\n',
                         encoding='utf-8')
    key_path.write_text(key + '\n')


def _run_treecluster(thresholds, results_path: Path):
    '''Run TreeCluster.py once per threshold, raising if any run fails.'''
    for thresh in thresholds:
        threshold_str = format_threshold(thresh)
        cmd = [
            'TreeCluster.py',
            '-i', results_path.joinpath('colabalign.tree').as_posix(),
            '-o', results_path.joinpath(f'clusters/{threshold_str}.tsv').as_posix(),
            '-t', threshold_str
        ]
        result = subprocess.run(cmd, capture_output=True, check=False)
        if result.returncode != 0:
            raise RuntimeError(
                f'TreeCluster.py failed for threshold {threshold_str} '
                f'(exit {result.returncode}): {result.stderr.decode(errors="ignore")}'
            )


def _parse_cluster_file(results_path: Path, threshold_str: str):
    '''Parse a TreeCluster.py output TSV into dict[cluster_num -> list of member names].'''
    clusters = {}
    cluster_file_path = results_path.joinpath(f'clusters/{threshold_str}.tsv')
    with open(cluster_file_path, 'r', encoding='UTF8') as cluster_file:
        for line in cluster_file:
            if line.startswith('SequenceName') or not line.strip():
                continue
            # Names are kept exactly: a label may start or end with a space.
            name, cluster_num = line.rstrip('\r\n').rsplit('\t', 1)
            clusters.setdefault(int(cluster_num), []).append(name)
    return clusters


def _copy_unclustered_members(member_names, files_by_stem, models_path, cluster_output_dir):
    '''Copy singleton/unclustered (-1) members over without any superposition.'''
    for name in member_names:
        original_file = files_by_stem.get(name)
        if original_file:
            copy(models_path.joinpath(original_file.name),
                 cluster_output_dir.joinpath(original_file.name))


def _superpose_member(
    name, reference_model_name, pair_store, files_by_stem, models_path, cluster_output_dir
    ):
    '''Superpose a single cluster member onto the reference (medoid) structure.'''
    transform_matrix = pair_store.transform(name, reference_model_name)
    if transform_matrix is None:
        print(
            f'Warning: no transform found for {name} -> {reference_model_name}, skipping superposition'
            )
        return

    model_file = files_by_stem.get(name)
    if model_file is None:
        return

    try:
        superpose_file(models_path.joinpath(model_file.name),
                       cluster_output_dir.joinpath(model_file.name), transform_matrix)
    except (OSError, ValueError) as error:
        print(f'Warning: could not superpose {name} onto {reference_model_name}: {error}')


def _process_cluster(cluster_num, member_names, ctx, cluster_output_dir):
    '''Copy the medoid and superpose the rest of a single cluster's members onto it.'''
    tmmatrix, pair_store, files_by_stem, models_path = ctx

    if cluster_num == -1:
        _copy_unclustered_members(member_names, files_by_stem, models_path, cluster_output_dir)
        return

    # Medoid selection: highest MEAN TM-score to the rest of the cluster,
    # not the single highest pairwise TM-score to any one member (which
    # can pick an atypical structure).
    reference_model_name = select_medoid(tmmatrix, member_names)

    ref_file = files_by_stem.get(reference_model_name)
    if ref_file is None:
        return

    copy(models_path.joinpath(ref_file.name), cluster_output_dir.joinpath(ref_file.name))

    for name in member_names:
        if name == reference_model_name:
            continue
        _superpose_member(
            name, reference_model_name, pair_store, files_by_stem, models_path, cluster_output_dir
            )


# pylint: disable=too-many-arguments,too-many-positional-arguments
def tree_clustering(thresholds, results_path: Path, tmmatrix: pd.DataFrame,
                     pair_store, model_list, models_path: Path, superpose: bool = True):
    '''
    Runs TreeCluster.py per threshold, superposes cluster members onto the
    cluster's medoid (highest MEAN TM-score to the rest of the cluster,
    not just the single highest pairwise TM-score), and returns
    dict[threshold_str -> dict[cluster_num -> list of member stems]].
    With superpose=False, only the cluster directories are created: no
    structure files are written.
    '''
    print('Calculating clusters from structural tree.')

    # 0.2 and 0.20 are the same run (and the same output folder).
    thresholds = list({format_threshold(t): t for t in thresholds}.values())
    _run_treecluster(thresholds, results_path)

    files_by_stem = {f.stem: f for f in model_list}
    ctx = (tmmatrix, pair_store, files_by_stem, models_path)
    all_clusters_by_threshold = {}

    # Nearby thresholds share most clusters. The medoid and superposition depend
    # only on the members, so each distinct cluster is superposed once and its
    # files are copied to the other thresholds.
    done = {}
    for thresh in thresholds:
        threshold_str = format_threshold(thresh)
        clusters = _parse_cluster_file(results_path, threshold_str)
        unknown = sorted({n for members in clusters.values() for n in members} - set(files_by_stem))
        if unknown:
            raise RuntimeError(
                f'TreeCluster.py returned names that are not in the tree: {unknown[:5]}')
        reused = 0

        for cluster_num, member_names in clusters.items():
            cluster_output_dir = results_path.joinpath(f'clusters/{threshold_str}/{cluster_num}')
            cluster_output_dir.mkdir(exist_ok=True, parents=True)
            if not superpose:
                continue
            key = (cluster_num == -1, frozenset(member_names))
            if cluster_num != -1 and key in done:
                # Copy only this cluster's members: the earlier folder may also
                # hold files left over from a previous run into the same output.
                for name in member_names:
                    model_file = files_by_stem.get(name)
                    source = done[key].joinpath(model_file.name) if model_file else None
                    if source is not None and source.is_file():
                        copy(source, cluster_output_dir.joinpath(source.name))
                reused += 1
                continue
            _process_cluster(cluster_num, member_names, ctx, cluster_output_dir)
            done[key] = cluster_output_dir

        all_clusters_by_threshold[threshold_str] = clusters
        print(f'Threshold {threshold_str}: {len(clusters)} cluster groups'
              + (f', {reused} reused from an earlier threshold.' if reused else '.'))

    return all_clusters_by_threshold
