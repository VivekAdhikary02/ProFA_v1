"""
Per-residue model quality signals.

Experimental structures: atomic B-factors averaged per residue and the
C-alpha B-factor normalised within each chain (z-score).
AlphaFold models store pLDDT in the B-factor column. ProFA treats B-factors as
pLDDT when the structure came from AlphaFold DB or its mmCIF carries the
ModelCIF quality block (_ma_qa_metric). pLDDT bands follow AlphaFold DB:
very high > 90, confident 70-90, low 50-70, very low < 50 (Jumper et al. 2021).
The predicted aligned error (PAE) matrix is read from AlphaFold DB's JSON file.
"""

from __future__ import annotations

import json
from typing import Any, Dict, Optional

import numpy as np

from profa.core.structure_data import residue_label

PLDDT_BANDS = [(90, 'Very high'), (70, 'Confident'), (50, 'Low'), (0, 'Very low')]


def is_predicted(loaded) -> bool:
    if getattr(loaded, 'source', '') == 'alphafold':
        return True
    text = getattr(loaded, 'text', '') or ''
    return '_ma_qa_metric' in text[:2_000_000]


def plddt_band(value: float) -> str:
    for cut, name in PLDDT_BANDS:
        if value > cut or cut == 0:
            return name
    return 'Very low'


def per_residue(pdb_data: Dict[str, Any], predicted: bool) -> Dict[str, Any]:
    protein = {c['chain_id'] for c in pdb_data.get('chains', []) if c.get('chain_type') == 'Protein'}
    rows, index = [], {}
    for a in pdb_data.get('coordinates', {}).get('atoms', []):
        if not a.get('is_standard_residue') or a['chain_id'] not in protein:
            continue
        key = (a['chain_id'], residue_label(a))
        if key not in index:
            index[key] = len(rows)
            rows.append({'chain_id': key[0], 'residue_id': key[1], 'residue_name': a['residue_name'],
                         'b': [], 'ca_b': None, 'occupancy': []})
        r = rows[index[key]]
        b = float(a.get('bfactor') or 0.0)
        r['b'].append(b); r['occupancy'].append(float(a.get('occupancy') if a.get('occupancy') is not None else 1.0))
        if a['atom_name'] == 'CA' and r['ca_b'] is None:
            r['ca_b'] = b
    for r in rows:
        r['mean_b'] = float(np.mean(r['b'])); r['min_occupancy'] = float(min(r['occupancy']))
        del r['b'], r['occupancy']
        if r['ca_b'] is None:
            r['ca_b'] = r['mean_b']
    for ch in {r['chain_id'] for r in rows}:
        sel = [r for r in rows if r['chain_id'] == ch]
        v = np.array([r['ca_b'] for r in sel])
        sd = v.std()
        for r, x in zip(sel, v):
            r['normalised_b'] = float((x - v.mean()) / sd) if sd > 0 else 0.0
    out: Dict[str, Any] = {'predicted': predicted, 'rows': rows}
    if predicted:
        for r in rows:
            r['plddt'] = r['ca_b']; r['band'] = plddt_band(r['ca_b'])
        vals = np.array([r['plddt'] for r in rows]) if rows else np.array([0.0])
        out['mean_plddt'] = float(vals.mean())
        out['band_fractions'] = {name: float(np.mean([r['band'] == name for r in rows])) if rows else 0.0
                                 for _, name in PLDDT_BANDS}
    else:
        b = np.array([r['ca_b'] for r in rows]) if rows else np.array([0.0])
        out['mean_ca_b'] = float(b.mean())
        out['high_b_residues'] = [r for r in rows if r['normalised_b'] > 2.0]
        out['partial_occupancy'] = sum(r['min_occupancy'] < 1.0 for r in rows)
    return out


def read_pae(data: bytes) -> Optional[np.ndarray]:
    """PAE matrix from an AlphaFold DB JSON file (current or older layouts)."""
    obj = json.loads(data)
    if isinstance(obj, list):
        obj = obj[0]
    if 'predicted_aligned_error' in obj:
        return np.array(obj['predicted_aligned_error'], dtype=float)
    if 'distance' in obj:                                  # 2021 layout: flat lists
        n = int(max(obj['residue1']))
        m = np.zeros((n, n))
        m[np.array(obj['residue1']) - 1, np.array(obj['residue2']) - 1] = obj['distance']
        return m
    return None


def pae_summary(pae: np.ndarray, cutoff: float = 5.0) -> Dict[str, Any]:
    return {'size': int(pae.shape[0]), 'mean': float(pae.mean()), 'max': float(pae.max()),
            'fraction_below_cutoff': float((pae < cutoff).mean()), 'cutoff': cutoff}
