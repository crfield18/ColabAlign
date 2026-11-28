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


def chunks(lst, n):
    '''Deal the list into n chunks whose sizes differ by at most one, for
    distributing work across a fixed number of worker processes.'''
    return [lst[i::n] for i in range(min(n, len(lst)))]


def content_hash(path) -> str:
    '''Full sha256 hex digest of a file's contents.'''
    with open(path, 'rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()


def select_medoid(tmmatrix, member_names):
    '''The member with the highest mean TM-score to the rest of the cluster.'''
    sub_matrix = tmmatrix.loc[list(member_names), list(member_names)]
    return sub_matrix.mean(axis=0).idxmax()


def file_contains_protein(pdb_path):
    '''Check both ATOM and HETATM lines, since USalign-alignable modified
    residues like MSE are conventionally recorded as HETATM.'''
    with open(pdb_path, 'r', encoding='utf-8') as f:
        for line in f:
            if line.startswith(('ATOM', 'HETATM')) and line[17:20].strip() in AA_CODES:
                return True
    return False


def extract_sequence(pdb_path):
    '''Extract the one-letter sequence of the first chain, one letter per residue
    USalign would read (ATOM C-alphas plus MSE).'''
    seq, seen_chain, seen_resnum = [], None, set()
    with open(pdb_path, 'r', encoding='utf8') as f:
        for line in f:
            if not line.startswith(('ATOM', 'HETATM')):
                continue
            if line[12:16].strip() != 'CA':
                continue
            resname = line[17:20].strip()
            # A HETATM "CA" is usually a calcium ion, not a C-alpha. Only keep
            # HETATM residues USalign also aligns (-het 2, i.e. MSE), so that
            # residue indices here match USalign's.
            if line.startswith('HETATM') and resname not in AA_CODES:
                continue
            chain_id = line[21].strip()
            resnum = line[22:27].strip()
            if seen_chain is None:
                seen_chain = chain_id
            if chain_id != seen_chain:
                break
            if resnum in seen_resnum:
                continue
            seen_resnum.add(resnum)
            seq.append(THREE_TO_ONE.get(resname, 'X'))
    return ''.join(seq)


def count_residues(pdb_path):
    '''Number of residues USalign will align for a single-chain file (at least 1).'''
    return max(len(extract_sequence(pdb_path)), 1)
