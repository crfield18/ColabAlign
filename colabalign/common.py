'''Shared constants and PDB parsing utilities, used by both structure_prep.py
and consensus.py so they can't silently drift apart from each other.'''

import hashlib
import multiprocessing
import sys

from Bio.Data.PDBData import protein_letters_3to1, protein_letters_3to1_extended

AA_STANDARD = set(protein_letters_3to1)

# selenomethionine (MSE) is compatible with US-align using the flag: -het 2
AA_MODIFIED_USALIGN_COMPATIBLE = {'MSE'}

AA_CODES = AA_STANDARD | AA_MODIFIED_USALIGN_COMPATIBLE

THREE_TO_ONE = {code: protein_letters_3to1_extended[code] for code in AA_CODES}

def process_context():
    '''Multiprocessing context for every ColabAlign worker pool.

    Python 3.12 and 3.13 default to fork() on Linux, which is unsafe once the
    progress-bar monitor thread is running and raises a DeprecationWarning.
    Use forkserver there, matching the Python 3.14 default, and keep spawn on
    macOS, which has been its default since Python 3.8. Every supported
    version then starts workers the same way.'''
    return multiprocessing.get_context('spawn' if sys.platform == 'darwin' else 'forkserver')


def content_hash(path) -> str:
    '''Full sha256 hex digest of a file's contents.'''
    with open(path, 'rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()


def select_medoid(tmmatrix, member_names):
    '''The member with the highest mean TM-score to the rest of the cluster.'''
    sub_matrix = tmmatrix.loc[list(member_names), list(member_names)]
    return sub_matrix.mean(axis=0).idxmax()


# US-align cannot align a chain with fewer residues than this.
MIN_USALIGN_RESIDUES = 3

# Residue names US-align recognises in PDB files (basic_fun.h, get_PDB_lines):
# their atom names are re-justified before the C-alpha (or C3') test.
_USALIGN_KNOWN_RESIDUES = AA_STANDARD | {
    'MSE', 'ASX', 'GLX', 'SEC', 'PYL', '  A', ' DA', '  C', ' DC', '  G', ' DG',
    '  U', 'PSU', '  I', ' DI', '  T',
}


def usalign_residue_names(pdb_path):
    '''Residue names, one per residue, that US-align reads from a PDB file.

    Mirrors US-align's PDB reader as ColabAlign runs it (-het 2 and the default
    -ter 2 and -atom auto): ATOM records plus HETATM MSE, from lines of at
    least 54 characters; one atom per residue (C-alpha, or C3' for nucleotides);
    the first alternate location of each residue; the first chain only; and
    nothing after the first END/ENDMDL record. Residue positions in US-align's
    alignments are indices into this list, so everything that maps them back
    onto sequences must read residues exactly this way.'''
    names, chain, altloc_of = [], None, {}
    with open(pdb_path, 'r', encoding='utf-8', errors='replace') as handle:
        for line in handle:
            line = line.rstrip('\n')
            if names and line.startswith('END'):
                break
            if len(line) < 54 or not (line.startswith('ATOM  ') or (
                    line.startswith('HETATM') and line[17:20] == 'MSE')):
                continue
            resname, atom = line[17:20], line[12:16]
            nucleotide = line[17] == ' ' and line[18] in 'D '
            if resname in _USALIGN_KNOWN_RESIDUES:
                # US-align re-justifies these atom names (and reads C3* as C3')
                atom = atom.strip()
                if len(atom) >= 2 and atom.endswith('*'):
                    atom = atom[:-1] + "'"
                wanted = "C3'" if nucleotide else 'CA'
            else:
                wanted = " C3'" if nucleotide else ' CA '
            if atom != wanted:
                continue
            residue = line[21:27]     # chain, residue number and insertion code
            if altloc_of.setdefault(residue, line[16]) != line[16]:
                continue
            if chain is None:
                chain = line[21]
            elif line[21] != chain:
                break
            names.append(resname.strip())
    return names


def file_contains_protein(pdb_path):
    '''True if US-align reads at least one amino-acid residue from the file
    (MSE included: it is conventionally recorded as HETATM).'''
    return any(name in AA_CODES for name in usalign_residue_names(pdb_path))


def extract_sequence(pdb_path):
    '''The one-letter sequence of the residues US-align reads (see
    usalign_residue_names), with X for anything that is not a standard amino
    acid or MSE.'''
    return ''.join(THREE_TO_ONE.get(name, 'X') for name in usalign_residue_names(pdb_path))


def count_residues(pdb_path):
    '''Number of residues USalign will align for a single-chain file (at least 1).'''
    return max(len(extract_sequence(pdb_path)), 1)
