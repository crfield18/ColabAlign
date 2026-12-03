'''Residue reading must match US-align's, residue for residue: the MSA maps
US-align's residue indices straight onto these sequences.'''

import subprocess

import numpy as np
import pytest

from colabalign.common import (
    count_residues, extract_sequence, file_contains_protein, usalign_residue_names,
)

RESIDUES = ['ALA', 'GLY', 'LEU', 'SER', 'VAL', 'GLU', 'LYS']


def _line(record, serial, atom, altloc, resname, chain, number, icode, xyz):
    x, y, z = xyz
    return (f'{record:<6}{serial:5d} {atom:<4}{altloc}{resname:>3} {chain}{number:4d}{icode}   '
            f'{x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00           C')


def _helix(n):
    t = np.arange(n) * np.deg2rad(100)
    return np.column_stack([2.3 * np.cos(t), 2.3 * np.sin(t), 1.5 * np.arange(n)])


def _cases():
    xyz = _helix(30)
    plain = [(i, RESIDUES[i % 7], p) for i, p in enumerate(xyz, 1)]
    cases = {}

    lines = []    # alternate locations: the first one listed for a residue wins
    for i, res, p in plain:
        if i == 5:
            lines += [_line('ATOM', i, ' CA', 'A', res, 'A', i, ' ', p),
                      _line('ATOM', i, ' CA', 'B', 'THR', 'A', i, ' ', p + 0.3)]
        elif i == 9:
            lines += [_line('ATOM', i, ' CA', 'B', 'TRP', 'A', i, ' ', p),
                      _line('ATOM', i, ' CA', 'A', res, 'A', i, ' ', p + 0.3)]
        else:
            lines.append(_line('ATOM', i, ' CA', ' ', res, 'A', i, ' ', p))
    cases['altloc'] = (lines, 'GLSVEKAGWSVEKAGLSVEKAGLSVEKAGL')

    lines = []    # HETATM: MSE is read; a GLY ligand and a calcium ion are not
    for i, res, p in plain:
        record, name = ('HETATM', 'MSE') if i == 10 else ('ATOM', res)
        lines.append(_line(record, i, ' CA', ' ', name, 'A', i, ' ', p))
    lines += ['TER', _line('HETATM', 40, ' CA', ' ', 'GLY', 'A', 101, ' ', (9, 9, 9)),
              _line('HETATM', 41, 'CA', ' ', ' CA', 'A', 102, ' ', (5, 5, 5))]
    cases['hetatm'] = (lines, 'GLSVEKAGLMVEKAGLSVEKAGLSVEKAGL')

    lines = (['MODEL        1'] + [_line('ATOM', i, ' CA', ' ', r, 'A', i, ' ', p)
                                   for i, r, p in plain[:20]]
             + ['ENDMDL', 'MODEL        2'] + [_line('ATOM', i, ' CA', ' ', 'TRP', 'A', i, ' ', p)
                                              for i, _, p in plain] + ['ENDMDL'])
    cases['models'] = (lines, 'GLSVEKAGLSVEKAGLSVEK')     # first model only

    numbers = ([(-3, ' '), (-2, ' '), (-1, ' '), (52, ' '), (52, 'A'), (52, 'B'), (53, ' ')]
               + [(999 + k, ' ') for k in range(18)] + [(1, ' '), (2, ' '), (52, ' '), (3, ' '),
                                                        (4, ' ')])
    lines = [_line('ATOM', i, ' CA', ' ', r, 'A', n, ic, p)
             for (i, r, p), (n, ic) in zip(plain, numbers)]
    cases['numbering'] = (lines, 'GLSVEKAGLSVEKAGLSVEKAGLSVEKAGL')   # repeats are kept

    lines = []    # atom-name justification, unknown residues, short lines
    for i, res, p in plain:
        if i in (3, 4):
            lines.append(_line('ATOM', i, 'CA', ' ', 'ALA', 'A', i, ' ', p))
        elif i == 6:
            lines.append(_line('ATOM', i, ' CA', ' ', 'UNK', 'A', i, ' ', p))
        elif i == 7:
            lines.append(_line('ATOM', i, 'CA', ' ', 'UNK', 'A', i, ' ', p))
        elif i == 8:
            lines.append(_line('ATOM', i, ' CA', ' ', 'LEU', 'A', i, ' ', p)[:50])
        else:
            lines.append(_line('ATOM', i, ' CA', ' ', res, 'A', i, ' ', p))
    cases['names'] = (lines, 'GLAAEXLSVEKAGLSVEKAGLSVEKAGL')

    lines = ([_line('ATOM', i, ' CA', ' ', r, 'A', i, ' ', p) for i, r, p in plain[:10]]
             + [_line('ATOM', i, ' CA', ' ', r, 'B', i, ' ', p) for i, r, p in plain[10:]])
    cases['chains'] = (lines, 'GLSVEKAGLS')                # first chain only
    return cases


CASES = _cases()


def _write(tmp_path, name):
    lines, _ = CASES[name]
    path = tmp_path / f'{name}.pdb'
    path.write_text('\n'.join(lines) + '\nEND\n')
    return path


@pytest.mark.parametrize('name', sorted(CASES))
def test_sequence_follows_usalign_reading_rules(tmp_path, name):
    path = _write(tmp_path, name)
    assert extract_sequence(path) == CASES[name][1]
    assert count_residues(path) == len(CASES[name][1])


@pytest.mark.parametrize('name', sorted(CASES))
def test_sequence_matches_usalign(tmp_path, name, usalign):
    path = _write(tmp_path, name)
    out = subprocess.run([usalign, str(path), str(path), '-het', '2'],
                         capture_output=True, check=True, text=True).stdout.splitlines()
    legend = next(i for i, line in enumerate(out) if line.startswith('(":" denotes'))
    assert extract_sequence(path) == out[legend + 1].replace('-', '')


def test_protein_check_ignores_hetatm_amino_acids(tmp_path):
    ligand_only = tmp_path / 'ligand.pdb'
    ligand_only.write_text(_line('HETATM', 1, ' CA', ' ', 'GLY', 'A', 1, ' ', (0, 0, 0)) + '\n')
    assert usalign_residue_names(ligand_only) == []
    assert not file_contains_protein(ligand_only)
    assert file_contains_protein(_write(tmp_path, 'hetatm'))
