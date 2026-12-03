'''The compiled tree builder, deep trees, unusual labels and superposition.'''

import io
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from Bio import Phylo
from Bio.PDB import PDBIO, PDBParser
from Bio.Phylo.TreeConstruction import DistanceMatrix, DistanceTreeConstructor

from colabalign.dendrogram import (
    _parse_cluster_file, grow_tree, superpose_file, transform_pdb_text, wpgma_newick,
)
from colabalign.panel import cut_options
from conftest import make_ca_trace, write_pdb

needs_treecluster = pytest.mark.skipif(shutil.which('TreeCluster.py') is None,
                                       reason='TreeCluster.py not on PATH')


def _biopython_newick(dist, names):
    lower = [row[:i + 1] for i, row in enumerate(dist.tolist())]
    tree = DistanceTreeConstructor().upgma(DistanceMatrix(names=list(names), matrix=lower))
    handle = io.StringIO()
    Phylo.write(tree, handle, 'newick')
    return handle.getvalue().strip()


def _matrices():
    rng = np.random.default_rng(0)
    for trial in range(60):
        n = int(rng.integers(2, 40))
        kind = trial % 4
        if kind == 0:
            points = rng.normal(size=(n, 3))
            dist = np.linalg.norm(points[:, None] - points[None], axis=2)
            dist /= dist.max() or 1
        elif kind == 1:      # few distinct values: many exact ties
            dist = rng.integers(0, 4, size=(n, n)) / 4.0
            dist = np.triu(dist, 1)
            dist += dist.T
        elif kind == 2:      # every distance equal
            dist = np.full((n, n), 0.3)
        else:                # rounded like ColabAlign's TM-score distances
            points = rng.normal(size=(n, 4))
            tm = np.exp(-np.linalg.norm(points[:, None] - points[None], axis=2) / 3)
            dist = np.clip(np.round(1 - tm, 4), 0, 1)
        np.fill_diagonal(dist, 0)
        names = [f's{i}' if i % 5 else f"odd ({i}),x'" for i in range(n)]
        yield dist, names


def test_compiled_tree_is_identical_to_biopython_upgma():
    for dist, names in _matrices():
        assert wpgma_newick(dist, names) == _biopython_newick(dist, names)


def test_tree_needs_two_structures():
    with pytest.raises(ValueError):
        wpgma_newick(np.zeros((1, 1)), ['only'])


def _ladder_tm(n):
    '''TM-scores whose average-linkage tree is a caterpillar n - 1 levels deep.'''
    idx = np.arange(n)
    dist = np.maximum.outer(idx, idx) / (n + 1)
    np.fill_diagonal(dist, 0)
    names = [f's{i}' for i in range(n)]
    return pd.DataFrame(1 - dist, index=names, columns=names)


def test_very_deep_trees_do_not_hit_the_recursion_limit(tmp_path):
    tm = _ladder_tm(1500)
    grow_tree(tm, [Path(f'{name}.pdb') for name in tm.index], tmp_path)
    options = cut_options(tmp_path / 'colabalign.tree')
    assert len(options) == 1499
    assert (options[-1].n_clusters, options[-1].n_singletons) == (1, 0)


@needs_treecluster
def test_deep_tree_clusters_with_treecluster(tmp_path):
    tm = _ladder_tm(1200)
    grow_tree(tm, [Path(f'{name}.pdb') for name in tm.index], tmp_path)
    (tmp_path / 'clusters').mkdir()
    subprocess.run(['TreeCluster.py', '-i', str(tmp_path / 'colabalign.tree'),
                    '-o', str(tmp_path / 'clusters' / '0.50.tsv'), '-t', '0.50'], check=True)
    clusters = _parse_cluster_file(tmp_path, '0.50')
    assert sorted(n for members in clusters.values() for n in members) == sorted(tm.index)


@needs_treecluster
def test_unusual_labels_survive_the_tree_and_treecluster(tmp_path):
    names = ['hh0 (1)A', 'bab,0A', 'x:yA', 'p[q]A', 'semi;A', 'model_', ' leadA', 'trail A',
             'eq=A', 'quote"A']
    rng = np.random.default_rng(3)
    tm = rng.uniform(0.3, 0.9, size=(len(names), len(names)))
    tm = (tm + tm.T) / 2
    np.fill_diagonal(tm, 1)
    grow_tree(pd.DataFrame(tm, index=names, columns=names),
              [Path(f'{name}.pdb') for name in names], tmp_path)
    (tmp_path / 'clusters').mkdir()
    subprocess.run(['TreeCluster.py', '-i', str(tmp_path / 'colabalign.tree'),
                    '-o', str(tmp_path / 'clusters' / '0.30.tsv'), '-t', '0.30'], check=True)
    clusters = _parse_cluster_file(tmp_path, '0.30')
    assert sorted(n for members in clusters.values() for n in members) == sorted(names)


def _random_transform(seed):
    rng = np.random.default_rng(seed)
    q, _ = np.linalg.qr(rng.normal(size=(3, 3)))
    if np.linalg.det(q) < 0:
        q[:, 0] *= -1
    return np.column_stack([rng.normal(size=3) * 20, q])


def test_superposition_matches_biopython_and_keeps_other_columns(tmp_path):
    source = write_pdb(tmp_path / 'raw.pdb', make_ca_trace([('helix', 25)], seed=4))
    model = tmp_path / 'model.pdb'
    io_ = PDBIO()
    io_.set_structure(PDBParser(QUIET=True).get_structure('m', source))
    io_.save(str(model))        # models are written by Biopython, as in the pipeline
    matrix = _random_transform(5)

    superpose_file(model, tmp_path / 'new.pdb', matrix)
    structure = PDBParser(QUIET=True).get_structure('m', model)
    structure.transform(matrix[:, 1:4].T, matrix[:, 0])
    io_.set_structure(structure)
    io_.save(str(tmp_path / 'biopython.pdb'))

    new = (tmp_path / 'new.pdb').read_text().splitlines()
    old = (tmp_path / 'biopython.pdb').read_text().splitlines()
    assert len(new) == len(old)
    for a, b in zip(new, old):
        if a.startswith(('ATOM', 'HETATM')):
            assert a[:30] == b[:30] and a[54:] == b[54:]
            assert np.allclose([float(a[k:k + 8]) for k in (30, 38, 46)],
                               [float(b[k:k + 8]) for k in (30, 38, 46)], atol=0.0011)
        else:
            assert a == b


def test_superposition_rejects_coordinates_that_do_not_fit():
    line = 'ATOM      1  CA  ALA A   1       1.000   2.000   3.000  1.00  0.00           C\n'
    far = np.column_stack([[10000.0, 0, 0], np.eye(3)])
    with pytest.raises(ValueError, match='do not fit'):
        transform_pdb_text(line, far)
    assert transform_pdb_text('REMARK only\n', far) == 'REMARK only\n'
