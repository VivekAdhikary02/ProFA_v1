"""
Residue contact maps, relative contact order and inter-chain contacts.

Contact map: two residues are in contact when any pair of their heavy atoms is
within the cut-off (default 4.5 A) or, for the C-alpha map, their CA atoms are
within 8 A.
Relative contact order (Plaxco KW, Simons KT, Baker D. J Mol Biol 1998;277:985-994):
RCO = sum(|i - j|) / (L * N) over all heavy-atom pairs within 6 A from different
residues of one chain, L the number of residues and N the number of such pairs.
"""

from __future__ import annotations

from typing import Any, Dict, List, Optional

import numpy as np
from scipy.spatial import cKDTree

from profa.core.structure_data import residue_label


def _heavy_protein_atoms(pdb_data: Dict[str, Any]):
    protein = {c['chain_id'] for c in pdb_data.get('chains', []) if c.get('chain_type') == 'Protein'}
    keys, order, xyz, res_of = [], {}, [], []
    for a in pdb_data.get('coordinates', {}).get('atoms', []):
        if not a.get('is_standard_residue') or a['chain_id'] not in protein:
            continue
        if (a.get('element') or a['atom_name'][:1]).upper() in ('H', 'D'):
            continue
        key = (a['chain_id'], residue_label(a))
        if key not in order:
            order[key] = len(keys)
            keys.append({'chain_id': key[0], 'residue_id': key[1], 'residue_name': a['residue_name']})
        xyz.append(a['coordinates']); res_of.append(order[key])
    return keys, np.array(xyz, dtype=float).reshape(-1, 3), np.array(res_of, dtype=int)


def contact_map(pdb_data: Dict[str, Any], cutoff: Optional[float] = None, mode: str = 'heavy') -> Dict[str, Any]:
    """Symmetric boolean residue-residue contact matrix over all protein residues."""
    if cutoff is None:
        cutoff = 8.0 if mode == 'ca' else 4.5
    keys, xyz, res_of = _heavy_protein_atoms(pdb_data)
    n = len(keys)
    mat = np.zeros((n, n), dtype=bool)
    if mode == 'ca':
        ca = {}
        for a in pdb_data['coordinates']['atoms']:
            if a['atom_name'] == 'CA' and a.get('is_standard_residue'):
                ca.setdefault((a['chain_id'], residue_label(a)), a['coordinates'])
        idx = [k for k, r in enumerate(keys) if (r['chain_id'], r['residue_id']) in ca]
        pts = np.array([ca[(keys[k]['chain_id'], keys[k]['residue_id'])] for k in idx]).reshape(-1, 3)
        for i, j in cKDTree(pts).query_pairs(cutoff):
            mat[idx[i], idx[j]] = mat[idx[j], idx[i]] = True
    elif n:
        pairs = cKDTree(xyz).query_pairs(cutoff, output_type='ndarray')
        if len(pairs):
            ri, rj = res_of[pairs[:, 0]], res_of[pairs[:, 1]]
            keep = ri != rj
            mat[ri[keep], rj[keep]] = True
            mat[rj[keep], ri[keep]] = True
    return {'residues': keys, 'matrix': mat, 'cutoff': cutoff, 'mode': mode}


def relative_contact_order(pdb_data: Dict[str, Any], cutoff: float = 6.0) -> Dict[str, Dict[str, float]]:
    keys, xyz, res_of = _heavy_protein_atoms(pdb_data)
    out = {}
    chains = sorted({k['chain_id'] for k in keys})
    for ch in chains:
        rid = [i for i, k in enumerate(keys) if k['chain_id'] == ch]
        pos = {r: p for p, r in enumerate(rid)}           # sequence position within chain
        mask = np.isin(res_of, rid)
        sub, sres = xyz[mask], res_of[mask]
        pairs = cKDTree(sub).query_pairs(cutoff, output_type='ndarray') if len(sub) else np.empty((0, 2), int)
        if not len(pairs):
            continue
        a = np.array([pos[r] for r in sres[pairs[:, 0]]]); b = np.array([pos[r] for r in sres[pairs[:, 1]]])
        sep = np.abs(a - b); sep = sep[sep > 0]
        L = len(rid)
        if len(sep):
            out[ch] = {'rco': float(sep.sum() / (L * len(sep))), 'aco': float(sep.mean()),
                       'contacts': int(len(sep)), 'length': L}
    return out


def interchain_contacts(pdb_data: Dict[str, Any], cutoff: float = 4.5) -> List[Dict[str, Any]]:
    cm = contact_map(pdb_data, cutoff)
    keys, mat = cm['residues'], cm['matrix']
    summary: Dict[tuple, Dict[str, Any]] = {}
    for i, j in zip(*np.nonzero(np.triu(mat))):
        a, b = keys[i], keys[j]
        if a['chain_id'] == b['chain_id']:
            continue
        pair = tuple(sorted((a['chain_id'], b['chain_id'])))
        s = summary.setdefault(pair, {'chain_a': pair[0], 'chain_b': pair[1], 'residue_pairs': 0,
                                      'residues_a': set(), 'residues_b': set()})
        s['residue_pairs'] += 1
        for r in (a, b):
            (s['residues_a'] if r['chain_id'] == pair[0] else s['residues_b']).add(r['residue_id'])
    return [{**s, 'residues_a': len(s['residues_a']), 'residues_b': len(s['residues_b'])} for s in summary.values()]
