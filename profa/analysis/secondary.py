"""
Secondary structure assignment with the DSSP algorithm (Kabsch W, Sander C.
Biopolymers 1983;22:2577-2637), implemented in NumPy so that ProFA needs no
external program.

Hydrogen bonds use the DSSP electrostatic energy with the -0.5 kcal/mol cut-off.
From them the classic eight DSSP states are assigned:
H (alpha helix), G (3-10 helix), I (pi helix), E (strand in a ladder),
B (isolated bridge), T (turn), S (bend) and '-' (none). The three-state
summary maps H, G and I to helix (H), E and B to strand (E) and the rest to coil (C).
Agreement with the reference program mkdssp is measured in tests/validation.
"""

from __future__ import annotations

from typing import Any, Dict, List

import numpy as np
from scipy.spatial import cKDTree

from profa.core.structure_data import residue_label

Q1Q2F = 0.084 * 332.0          # DSSP electrostatic constant (kcal/mol * A)
HBOND_CUTOFF = -0.5            # kcal/mol
MIN_DISTANCE = 0.5             # A, guards against overlapping atoms
CA_PAIR_CUTOFF = 9.0           # A, residues further apart cannot H-bond
MAX_PEPTIDE_CN = 2.5           # A, peptide bond limit (chain-break rule)
BEND_ANGLE = 70.0              # degrees
SS3 = {'H': 'H', 'G': 'H', 'I': 'H', 'E': 'E', 'B': 'E'}


def _backbone(pdb_data: Dict[str, Any]):
    """Residues with complete N, CA, C, O, in model order, plus their backbone coordinates."""
    protein_chains = {c['chain_id'] for c in pdb_data.get('chains', []) if c.get('chain_type') == 'Protein'}
    residues, index = [], {}
    for atom in pdb_data.get('coordinates', {}).get('atoms', []):
        if not atom.get('is_standard_residue') or atom['chain_id'] not in protein_chains:
            continue
        key = (atom['chain_id'], residue_label(atom))
        if key not in index:
            index[key] = len(residues)
            residues.append({'chain_id': atom['chain_id'], 'residue_id': residue_label(atom),
                             'residue_name': atom['residue_name'], 'atoms': {}})
        residues[index[key]]['atoms'].setdefault(atom['atom_name'], atom['coordinates'])
    residues = [r for r in residues if all(n in r['atoms'] for n in ('N', 'CA', 'C', 'O'))]
    xyz = {n: np.array([r['atoms'][n] for r in residues], dtype=float).reshape(-1, 3) for n in ('N', 'CA', 'C', 'O')}
    return residues, xyz


def assign_secondary_structure(pdb_data: Dict[str, Any]) -> Dict[str, Any]:
    """DSSP states for every protein residue with a complete backbone."""
    residues, X = _backbone(pdb_data)
    n = len(residues)
    out: Dict[str, Any] = {'method': 'DSSP (Kabsch and Sander 1983), ProFA NumPy implementation',
                           'residues': [], 'counts': {}, 'fractions': {}}
    if n < 3:
        return out
    N, CA, C, O = X['N'], X['CA'], X['C'], X['O']

    # connectivity: residue k is bonded to k-1 when same chain and C(k-1)-N(k) <= 2.5 A
    linked = np.zeros(n, dtype=bool)
    same_chain = np.array([residues[k]['chain_id'] == residues[k - 1]['chain_id'] for k in range(1, n)])
    linked[1:] = same_chain & (np.linalg.norm(N[1:] - C[:-1], axis=1) <= MAX_PEPTIDE_CN)
    segment = np.cumsum(~linked)          # residues with the same value form one unbroken segment

    # amide hydrogen: along the bisector-free DSSP rule, 1 A from N opposite the previous C=O
    H = N.copy()
    co = C[:-1] - O[:-1]
    co /= np.linalg.norm(co, axis=1)[:, None]
    H[1:] = np.where(linked[1:, None], N[1:] + co, N[1:])
    has_h = linked & np.array([r['residue_name'] != 'PRO' for r in residues])

    # hydrogen-bond energies E[i, j] for C=O of i accepting from N-H of j
    hb = np.zeros((n, n), dtype=bool)
    pairs = cKDTree(CA).query_pairs(CA_PAIR_CUTOFF, output_type='ndarray')
    if len(pairs):
        both = np.vstack([pairs, pairs[:, ::-1]])
        i, j = both[:, 0], both[:, 1]
        keep = (np.abs(i - j) > 1) | (segment[i] != segment[j])
        keep &= has_h[j]
        i, j = i[keep], j[keep]
        d = lambda a, b: np.maximum(np.linalg.norm(a - b, axis=1), MIN_DISTANCE)
        e = Q1Q2F * (1 / d(O[i], N[j]) + 1 / d(C[i], H[j]) - 1 / d(O[i], H[j]) - 1 / d(C[i], N[j]))
        ok = e < HBOND_CUTOFF
        hb[i[ok], j[ok]] = True

    def bonded(a, b):
        return 0 <= a < n and 0 <= b < n and hb[a, b]

    def same_seg(a, b):
        return 0 <= a < n and 0 <= b < n and segment[a] == segment[b]

    ss = np.array(['-'] * n, dtype='<U1')

    # n-turns at i: C=O(i) -> N-H(i+n), all within one segment
    turn = {k: np.array([same_seg(i, i + k) and bonded(i, i + k) for i in range(n)]) for k in (3, 4, 5)}

    # bridges and ladders (E, B)
    bridges = []                 # (i, j, 'p' or 'a') with i < j
    candidates = set()
    for a_, b_ in zip(*np.nonzero(hb)):
        for x, y in ((a_ + 1, b_), (a_, b_ - 1), (a_, b_), (a_ + 1, b_ - 1)):
            candidates.add((min(x, y), max(x, y)))
    for i, j in sorted(candidates):
        if j - i < 3 or i < 1 or j > n - 2:
            continue
        if not (same_seg(i - 1, i + 1) and same_seg(j - 1, j + 1)):
            continue
        if (bonded(i - 1, j) and bonded(j, i + 1)) or (bonded(j - 1, i) and bonded(i, j + 1)):
            bridges.append((i, j, 'p'))
        if (bonded(i, j) and bonded(j, i)) or (bonded(i - 1, j + 1) and bonded(j - 1, i + 1)):
            bridges.append((i, j, 'a'))
    ladders: List[List] = []
    for b in sorted(bridges):
        for lad in ladders:
            li, lj, lt = lad[-1]
            if lt == b[2] and b[0] == li + 1 and b[1] == (lj + 1 if lt == 'p' else lj - 1):
                lad.append(b)
                break
        else:
            ladders.append([b])
    # bulge-linked ladders: gaps of at most 1 on one strand and 4 on the other
    linked_lad = [False] * len(ladders)
    for a in range(len(ladders)):
        for b in range(a + 1, len(ladders)):
            la, lb = ladders[a], ladders[b]
            if la[0][2] != lb[0][2]:
                continue
            first, second = (la, lb) if la[0][0] < lb[0][0] else (lb, la)
            gi = second[0][0] - first[-1][0]
            gj = (second[0][1] - first[-1][1]) if first[0][2] == 'p' else (first[-1][1] - second[0][1])
            if gi > 0 and gj > 0 and ((gi <= 2 and gj <= 5) or (gi <= 5 and gj <= 2)) and same_seg(first[-1][0], second[0][0]):
                linked_lad[a] = linked_lad[b] = True
                lo_i, hi_i = first[-1][0], second[0][0]
                lo_j, hi_j = sorted((first[-1][1], second[0][1]))
                ss[lo_i:hi_i + 1] = 'E'
                ss[lo_j:hi_j + 1] = 'E'
    for k, lad in enumerate(ladders):
        state = 'E' if len(lad) > 1 or linked_lad[k] else 'B'
        for i, j, _ in lad:
            for r in (i, j):
                if not (state == 'B' and ss[r] == 'E'):
                    ss[r] = state

    # helices: two consecutive n-turns at i-1 and i make residues i..i+n-1 helical
    def helix(k, letter, allowed):
        for i in range(1, n - k):
            if turn[k][i - 1] and turn[k][i] and all(ss[r] in allowed for r in range(i, i + k)):
                ss[i:i + k] = letter
    helix(4, 'H', {'-', 'H', 'T', 'S'})
    helix(3, 'G', {'-', 'T', 'S', 'G'})          # a 3-10 helix extends over consecutive 3-turns, as in DSSP
    helix(5, 'I', {'-', 'H', 'T', 'S', 'I'})

    # turns and bends
    for k in (3, 4, 5):
        for i in range(n - k):
            if turn[k][i]:
                for r in range(i + 1, i + k):
                    if ss[r] == '-':
                        ss[r] = 'T'
    for i in range(2, n - 2):
        if ss[i] == '-' and same_seg(i - 2, i + 2):
            a, b = CA[i] - CA[i - 2], CA[i + 2] - CA[i]
            cos = np.dot(a, b) / (np.linalg.norm(a) * np.linalg.norm(b))
            if np.degrees(np.arccos(np.clip(cos, -1, 1))) > BEND_ANGLE:
                ss[i] = 'S'

    for k, r in enumerate(residues):
        out['residues'].append({'chain_id': r['chain_id'], 'residue_id': r['residue_id'],
                                'residue_name': r['residue_name'], 'dssp': str(ss[k]),
                                'ss3': SS3.get(str(ss[k]), 'C')})
    letters = [x['ss3'] for x in out['residues']]
    out['counts'] = {s: letters.count(s) for s in ('H', 'E', 'C')}
    out['fractions'] = {s: out['counts'][s] / len(letters) for s in ('H', 'E', 'C')}
    out['dssp_counts'] = {s: int((ss == s).sum()) for s in 'HGIEBTS-'}
    return out
