"""
Comparison of two structures (or two chains).

Residues are paired by a global sequence alignment (Biopython PairwiseAligner,
BLOSUM62, gap open -10, extend -0.5). C-alpha atoms of paired residues are then
superposed to maximise the TM-score (Zhang and Skolnick, Proteins 2004;57:702-710),
with the search of the TM-score program: seed superpositions on fragments of
length L, L/2, L/4 ... (at least 4) are refined by repeatedly superposing on
the pairs closer than d0 (widened when fewer than 3 remain).
    TM = (1/L_norm) sum 1 / (1 + (d_i/d0)^2),  d0 = 1.24 (L_norm - 15)^(1/3) - 1.8 (at least 0.5)
TM-score is given normalised by the length of each structure. RMSD is the
optimal superposition over all paired C-alpha atoms (Kabsch 1976).
Per paired residue: C-alpha shift after the TM superposition, and the change in
the C-alpha virtual bond angle (delta kappa) and torsion (delta tau), which need
no superposition.
"""

from __future__ import annotations

from typing import Any, Dict, List, Optional, Tuple

import numpy as np
from Bio import Align
from Bio.Align import substitution_matrices

from profa.analysis.ca_geometry import kappa_tau
from profa.core.structure_data import get_protein_ca_atoms, one_letter


def kabsch(P: np.ndarray, Q: np.ndarray, w: Optional[np.ndarray] = None) -> Tuple[np.ndarray, np.ndarray]:
    """Rotation R and translation t minimising |(P R + t) - Q| (rows are points)."""
    pc, qc = P.mean(axis=0), Q.mean(axis=0)
    H = (P - pc).T @ (Q - qc)
    U, S, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    D = np.diag([1, 1, d])
    R = U @ D @ Vt
    return R, qc - pc @ R


def rmsd(P, Q) -> float:
    R, t = kabsch(P, Q)
    return float(np.sqrt(((P @ R + t - Q) ** 2).sum(axis=1).mean()))


def d0_of(L: int) -> float:
    return max(0.5, 1.24 * (L - 15) ** (1 / 3) - 1.8) if L > 15 else 0.5


def tm_superpose(P: np.ndarray, Q: np.ndarray, L_norm: int, max_iter: int = 20):
    """Best TM-score superposition of paired points P onto Q (TM-score program search)."""
    n = len(P)
    d0 = d0_of(L_norm)
    d0_search = min(max(d0, 4.5), 8.0)
    best = (-1.0, np.eye(3), np.zeros(3))
    L_init = n
    seeds = []
    while L_init >= 4:
        seeds.append(L_init)
        if L_init == 4:
            break
        L_init = max(4, L_init // 2)
    for L in seeds:
        step = max(1, L // 2) if L < n else 1
        for start in range(0, n - L + 1, step):
            idx = np.arange(start, start + L)
            for _ in range(max_iter):
                R, t = kabsch(P[idx], Q[idx])
                d = np.linalg.norm(P @ R + t - Q, axis=1)
                tm = float((1 / (1 + (d / d0) ** 2)).sum() / L_norm)
                if tm > best[0]:
                    best = (tm, R, t)
                cut = d0_search
                new = np.nonzero(d < cut)[0]
                while len(new) < 3 and cut < 50:
                    cut += 0.5
                    new = np.nonzero(d < cut)[0]
                if np.array_equal(new, idx):
                    break
                idx = new
    return best


def _residues(pdb_data, chain: Optional[str]):
    chains = get_protein_ca_atoms(pdb_data)
    keys = [chain] if chain else sorted(chains)
    out = []
    for ch in keys:
        for a in chains.get(ch, []):
            out.append({'chain_id': ch, 'residue_id': f"{a['residue_id']}{a.get('insertion_code', '')}",
                        'residue_name': a['residue_name'], 'xyz': np.array(a['coordinates'], dtype=float)})
    return out


def align_residues(ra: List[Dict], rb: List[Dict]) -> List[Tuple[int, int]]:
    sa = ''.join(one_letter(r['residue_name']) for r in ra)
    sb = ''.join(one_letter(r['residue_name']) for r in rb)
    al = Align.PairwiseAligner()
    al.substitution_matrix = substitution_matrices.load('BLOSUM62')
    al.open_gap_score, al.extend_gap_score = -10, -0.5
    al.mode = 'global'
    best = al.align(sa, sb)[0]
    pairs = []
    for (a0, a1), (b0, b1) in zip(*best.aligned):
        pairs.extend(zip(range(a0, a1), range(b0, b1)))
    return pairs


def compare(pdb_a: Dict[str, Any], pdb_b: Dict[str, Any], chain_a: Optional[str] = None,
            chain_b: Optional[str] = None) -> Dict[str, Any]:
    ra, rb = _residues(pdb_a, chain_a), _residues(pdb_b, chain_b)
    if len(ra) < 5 or len(rb) < 5:
        return {'error': 'each structure needs at least 5 protein residues'}
    pairs = align_residues(ra, rb)
    if len(pairs) < 5:
        return {'error': 'fewer than 5 residues could be paired'}
    P = np.array([ra[i]['xyz'] for i, _ in pairs]); Q = np.array([rb[j]['xyz'] for _, j in pairs])
    identity = sum(ra[i]['residue_name'] == rb[j]['residue_name'] for i, j in pairs) / len(pairs)
    tm_a, R, t = tm_superpose(P, Q, len(ra))
    tm_b, Rb, tb = tm_superpose(P, Q, len(rb))
    if tm_b > tm_a:                          # use the superposition that is better for the shorter chain
        R_use, t_use = (Rb, tb) if len(rb) <= len(ra) else (R, t)
    else:
        R_use, t_use = (R, t) if len(ra) <= len(rb) else (Rb, tb)
    shift = np.linalg.norm(P @ R_use + t_use - Q, axis=1)
    ka = {(r['chain_id'], r['residue_id']): r for r in kappa_tau(pdb_a)}
    kb = {(r['chain_id'], r['residue_id']): r for r in kappa_tau(pdb_b)}
    rows = []
    for (i, j), s in zip(pairs, shift):
        a, b = ra[i], rb[j]
        x, y = ka.get((a['chain_id'], a['residue_id'])), kb.get((b['chain_id'], b['residue_id']))
        dk = (y['kappa'] - x['kappa']) if x and y else None
        dt = None
        if x and y and x['tau'] is not None and y['tau'] is not None:
            dt = (y['tau'] - x['tau'] + 180) % 360 - 180
        rows.append({'chain_a': a['chain_id'], 'residue_a': a['residue_id'], 'name_a': a['residue_name'],
                     'chain_b': b['chain_id'], 'residue_b': b['residue_id'], 'name_b': b['residue_name'],
                     'shift': float(s), 'kappa_a': x['kappa'] if x else None, 'kappa_b': y['kappa'] if y else None,
                     'delta_kappa': dk, 'delta_tau': dt})
    dks = [abs(r['delta_kappa']) for r in rows if r['delta_kappa'] is not None]
    return {'length_a': len(ra), 'length_b': len(rb), 'aligned': len(pairs), 'identity': identity,
            'tm_score_a': tm_a, 'tm_score_b': tm_b, 'rmsd': rmsd(P, Q), 'rows': rows,
            'mean_abs_delta_kappa': float(np.mean(dks)) if dks else None,
            'largest_angle_changes': sorted([r for r in rows if r['delta_kappa'] is not None],
                                            key=lambda r: -abs(r['delta_kappa']))[:10]}
