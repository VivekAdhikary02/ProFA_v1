"""
C-alpha virtual geometry: the virtual bond angle (kappa) at each residue and
the virtual torsion (tau), with reference percentiles from high-quality structures.

Definitions (residue i, consecutive bonded C-alpha atoms):
  kappa_i = interior angle CA(i-1)-CA(i)-CA(i+1), identical to ProFA's
            "C-alpha virtual bond angle" (180 degrees minus the angle between
            the successive CA-CA vectors)
  tau_i   = dihedral CA(i-1)-CA(i)-CA(i+1)-CA(i+2)
Angles or torsions that would span a chain break are not computed.

The reference (profa/data/ca_reference.json.gz) is built by
tools/build_ca_reference.py from chains of the MolProbity Top8000 set
(Williams et al., Protein Sci 2018;27:293-315; data CC BY 4.0, Richardson Lab,
Duke University), using residues whose three C-alpha atoms have B < 30 and
occupancy 1.
"""

from __future__ import annotations

from profa.core.structure_data import parent_name

import gzip
import json
from functools import lru_cache
from pathlib import Path
from typing import Any, Dict, List, Optional

import numpy as np

from profa.analysis.angles import MAX_CA_STEP, MAX_PEPTIDE_CN, _backbone_lookup
from profa.core.structure_data import get_protein_ca_atoms

REFERENCE_FILE = Path(__file__).resolve().parents[1] / 'data' / 'ca_reference.json.gz'
DEFAULT_LOW, DEFAULT_HIGH = 0.5, 99.5     # percentile flags (two-sided)
MIN_GROUP = 300                            # smallest reference group used for a percentile


def _dihedral(p0, p1, p2, p3) -> float:
    b0, b1, b2 = p0 - p1, p2 - p1, p3 - p2
    b1n = b1 / np.linalg.norm(b1)
    v = b0 - np.dot(b0, b1n) * b1n
    w = b2 - np.dot(b2, b1n) * b1n
    x = np.dot(v, w)
    y = np.dot(np.cross(b1n, v), w)
    return float(np.degrees(np.arctan2(y, x)))


def _interior(p0, p1, p2) -> float:
    v1, v2 = p1 - p0, p2 - p1
    cos = np.dot(v1, v2) / (np.linalg.norm(v1) * np.linalg.norm(v2))
    return float(180.0 - np.degrees(np.arccos(np.clip(cos, -1.0, 1.0))))


def ca_trace(pdb_data: Dict[str, Any]) -> Dict[str, List[Dict[str, Any]]]:
    """Per chain: CA atoms with a flag telling whether each is bonded to the next."""
    backbone = _backbone_lookup(pdb_data)
    traces = {}
    for chain_id, atoms in get_protein_ca_atoms(pdb_data).items():
        rows = []
        for k, atom in enumerate(atoms):
            label = f"{atom['residue_id']}{atom.get('insertion_code', '')}"
            rows.append({'chain_id': chain_id, 'residue_id': label, 'residue_name': atom['residue_name'],
                         'xyz': np.array(atom['coordinates'], dtype=float),
                         'bfactor': float(atom.get('bfactor') or 0.0),
                         'occupancy': float(atom.get('occupancy') if atom.get('occupancy') is not None else 1.0),
                         'bonded_next': False})
        for k in range(len(rows) - 1):
            c_atom = backbone.get((chain_id, rows[k]['residue_id']), {}).get('C')
            n_atom = backbone.get((chain_id, rows[k + 1]['residue_id']), {}).get('N')
            if c_atom is not None and n_atom is not None:
                rows[k]['bonded_next'] = float(np.linalg.norm(n_atom - c_atom)) <= MAX_PEPTIDE_CN
            else:
                rows[k]['bonded_next'] = float(np.linalg.norm(rows[k + 1]['xyz'] - rows[k]['xyz'])) <= MAX_CA_STEP
        traces[chain_id] = rows
    return traces


def kappa_tau(pdb_data: Dict[str, Any]) -> List[Dict[str, Any]]:
    """One row per residue that has a virtual bond angle; tau where defined."""
    out = []
    for chain_id, t in ca_trace(pdb_data).items():
        for i in range(1, len(t) - 1):
            if not (t[i - 1]['bonded_next'] and t[i]['bonded_next']):
                continue
            kappa = _interior(t[i - 1]['xyz'], t[i]['xyz'], t[i + 1]['xyz'])
            tau = None
            if i + 2 < len(t) and t[i + 1]['bonded_next']:
                tau = _dihedral(t[i - 1]['xyz'], t[i]['xyz'], t[i + 1]['xyz'], t[i + 2]['xyz'])
            out.append({'chain_id': chain_id, 'residue_id': t[i]['residue_id'], 'residue_name': t[i]['residue_name'],
                        'previous': t[i - 1]['residue_id'], 'next': t[i + 1]['residue_id'],
                        'kappa': kappa, 'tau': tau,
                        'max_bfactor': max(t[i - 1]['bfactor'], t[i]['bfactor'], t[i + 1]['bfactor']),
                        'min_occupancy': min(t[i - 1]['occupancy'], t[i]['occupancy'], t[i + 1]['occupancy']),
                        'ca_xyz': [round(float(x), 3) for x in t[i]['xyz']]})
    return out


@lru_cache(maxsize=1)
def load_reference() -> Optional[Dict[str, Any]]:
    if not REFERENCE_FILE.exists():
        return None
    return json.loads(gzip.decompress(REFERENCE_FILE.read_bytes()))


def _percentile(value: float, quantiles: List[float]) -> float:
    """Empirical percentile of value given 1001 evenly spaced quantiles (0, 0.1, ..., 100 %)."""
    q = np.asarray(quantiles)
    return float(np.interp(value, q, np.linspace(0, 100, len(q)), left=0.0, right=100.0))


def _group(ref, resname: str, ss3: Optional[str]):
    resname = parent_name(resname)                 # modified residues use their parent's statistics
    groups = ref['kappa_quantiles']
    for key in ([f"{resname}|{ss3}"] if ss3 else []) + [resname, f"ALL|{ss3}" if ss3 else None, 'ALL']:
        if key and key in groups and groups[key]['n'] >= MIN_GROUP:
            return key, groups[key]
    return 'ALL', groups['ALL']


def _kt_region(ref, kappa: float, tau: Optional[float], resname: str) -> Optional[float]:
    if tau is None:
        return None
    grid = ref['kappa_tau']
    k0, kstep, nk = grid['kappa_min'], grid['kappa_step'], grid['kappa_bins']
    t0, tstep, nt = grid['tau_min'], grid['tau_step'], grid['tau_bins']
    ki = int((kappa - k0) // kstep)
    ti = int((tau - t0) // tstep) % nt
    if ki < 0 or ki >= nk:
        return 0.0
    key = ('GLY' if parent_name(resname) == 'GLY' else 'NONGLY')
    key = key if key in grid['pct'] else 'ALL'
    return float(grid['pct'][key][ki][ti])


def annotate(pdb_data: Dict[str, Any], ss_by_residue: Optional[Dict] = None,
             low: float = DEFAULT_LOW, high: float = DEFAULT_HIGH) -> Dict[str, Any]:
    """kappa/tau rows with reference percentiles and flags."""
    rows = kappa_tau(pdb_data)
    ref = load_reference()
    for r in rows:
        ss3 = (ss_by_residue or {}).get((r['chain_id'], r['residue_id']))
        r['ss3'] = ss3
        if ref:
            group_key, group = _group(ref, r['residue_name'], ss3)
            pct = _percentile(r['kappa'], group['q'])
            r['reference_group'] = group_key
            r['kappa_percentile'] = pct
            r['kappa_tau_region'] = _kt_region(ref, r['kappa'], r['tau'], r['residue_name'])
            if pct < low:
                r['flag'] = 'compressed'
            elif pct > high:
                r['flag'] = 'extended'
            elif r['kappa_tau_region'] is not None and r['kappa_tau_region'] < low:
                r['flag'] = 'rare angle-torsion pair'
            else:
                r['flag'] = ''
    flagged = [r for r in rows if r.get('flag')]
    return {'rows': rows, 'flagged': flagged, 'low': low, 'high': high,
            'reference': ref['provenance'] if ref else None}
