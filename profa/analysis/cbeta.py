"""
C-beta deviation (Lovell et al., Proteins 2003;50:437-450): distance between the
modelled C-beta and the ideal C-beta built from N, CA and C. Values of 0.25 A or
more are outliers, as in MolProbity. Glycine has no C-beta and is skipped.

The ideal position follows MolProbity (mmtbx.validation.cbetadev, without the
optional phi/psi correction): two C-beta positions are built, one from the
N-CA-CB angle and N-C-CA-CB dihedral and one from the C-CA-CB angle and
C-N-CA-CB dihedral, with residue-class ideal values (Ala, Pro, beta-branched
Val/Thr/Ile, all others). Their mean is rescaled to the ideal CA-CB distance.
"""

from __future__ import annotations

from typing import Any, Dict, List

import numpy as np

from profa.analysis.interactions import _residues

OUTLIER = 0.25
# dist, angleCAB, dihedralNCAB, angleNAB, dihedralCNAB (mmtbx.validation.cbetadev)
IDEAL = {'ALA': (1.536, 110.1, 122.9, 110.6, -122.6), 'PRO': (1.530, 112.2, 115.1, 103.0, -120.7),
         'BRANCHED': (1.540, 109.1, 123.4, 111.5, -122.0), 'OTHER': (1.530, 110.1, 122.8, 110.5, -122.6)}


def _params(resname):
    if resname in ('ALA', 'PRO'):
        return IDEAL[resname]
    if resname in ('VAL', 'THR', 'ILE'):
        return IDEAL['BRANCHED']
    return IDEAL['OTHER']


def _rotate(p, a1, a2, angle_deg):
    """Rotate point p about the axis a1 -> a2 by angle (right-hand rule)."""
    k = a2 - a1
    k = k / np.linalg.norm(k)
    v = p - a1
    t = np.radians(angle_deg)
    return a1 + v * np.cos(t) + np.cross(k, v) * np.sin(t) + k * np.dot(k, v) * (1 - np.cos(t))


def _construct_fourth(N, CA, C, dist, angle, dihedral, method):
    r0, r1, r2 = (N, C, CA) if method == 'NCAB' else (C, N, CA)
    c = np.cross(r2 - r1, r0 - r1)
    c = c * dist / np.linalg.norm(c) + r2
    newd = _rotate(c, r1, r2, dihedral - 90)
    c2 = np.cross(newd - r2, r1 - r2)
    c2 = c2 * dist / np.linalg.norm(c2) + r2
    return _rotate(newd, r2, c2, 90 - angle)


def ideal_cb(N, CA, C, resname='ALA'):
    dist, a_cab, d_ncab, a_nab, d_cnab = _params(resname)
    b1 = _construct_fourth(N, CA, C, dist, a_cab, d_ncab, 'NCAB')
    b2 = _construct_fourth(N, CA, C, dist, a_nab, d_cnab, 'CNAB')
    beta = (b1 + b2) / 2
    v = beta - CA
    return CA + v * dist / np.linalg.norm(v)


def cbeta_deviations(pdb_data: Dict[str, Any]) -> Dict[str, Any]:
    rows: List[Dict[str, Any]] = []
    for r in _residues(pdb_data):
        A = r['atoms']
        if r['residue_name'] == 'GLY' or not all(k in A for k in ('N', 'CA', 'C', 'CB')):
            continue
        dev = float(np.linalg.norm(A['CB'] - ideal_cb(A['N'], A['CA'], A['C'], r['residue_name'])))
        rows.append({'chain_id': r['chain_id'], 'residue_id': r['residue_id'], 'residue_name': r['residue_name'],
                     'deviation': dev, 'outlier': dev >= OUTLIER})
    return {'rows': rows, 'outliers': [x for x in rows if x['outlier']],
            'mean': float(np.mean([x['deviation'] for x in rows])) if rows else 0.0}
