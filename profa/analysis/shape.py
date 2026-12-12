"""
Shape and compactness from C-alpha atoms (unweighted).

Gyration tensor S = (1/N) sum (r - r_mean)(r - r_mean)^T with eigenvalues
l1 >= l2 >= l3. Radius of gyration Rg = sqrt(l1 + l2 + l3); asphericity
b = l1 - (l2 + l3)/2; acylindricity c = l2 - l3; relative shape anisotropy
k2 = 1.5 (l1^2 + l2^2 + l3^2)/(l1 + l2 + l3)^2 - 0.5 (0 sphere, 1 rod)
(Theodorou and Suter 1985). Expected Rg for a compact globular protein of
N residues: 2.2 N^0.38 A (Skolnick, Kolinski and Ortiz 1997, as used by
Kuszewski, Gronenborn and Clore 1999); the ratio Rg/expected is shown as a
compactness indicator (around 1 for compact globules, larger for extended or
multidomain chains). Dmax is the largest C-alpha - C-alpha distance.
"""

from __future__ import annotations

from typing import Any, Dict

import numpy as np
from scipy.spatial.distance import pdist

from profa.core.structure_data import get_protein_ca_atoms


def descriptors(xyz: np.ndarray) -> Dict[str, float]:
    n = len(xyz)
    c = xyz - xyz.mean(axis=0)
    S = c.T @ c / n
    l = np.sort(np.linalg.eigvalsh(S))[::-1]
    tr = l.sum()
    rg = float(np.sqrt(tr))
    expected = 2.2 * n ** 0.38
    return {'residues': n, 'rg': rg, 'expected_rg': expected, 'rg_ratio': rg / expected,
            'asphericity': float(l[0] - 0.5 * (l[1] + l[2])), 'acylindricity': float(l[1] - l[2]),
            'anisotropy': float(1.5 * (l ** 2).sum() / tr ** 2 - 0.5),
            'principal_axes': [float(np.sqrt(x)) for x in l],
            'dmax': float(pdist(xyz).max()) if n > 1 else 0.0}


def shape(pdb_data: Dict[str, Any]) -> Dict[str, Any]:
    chains = get_protein_ca_atoms(pdb_data)
    out = {'chains': {}}
    allxyz = []
    for ch, atoms in chains.items():
        xyz = np.array([a['coordinates'] for a in atoms], dtype=float)
        if len(xyz) >= 3:
            out['chains'][ch] = descriptors(xyz)
            allxyz.append(xyz)
    if allxyz:
        out['whole'] = descriptors(np.vstack(allxyz))
    return out
