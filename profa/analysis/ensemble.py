"""
Multi-model ensembles (NMR bundles, or any file with several models).

Models are compared on the C-alpha atoms present in every model. Superposition
is iterative: all models are fitted to model 1, then repeatedly to the mean
structure until it stops changing (Kabsch 1976). Per residue: root-mean-square
fluctuation (RMSF) about the mean, and the spread of the C-alpha virtual bond
angle (standard deviation of kappa across models), a superposition-free measure
of local backbone variability. Also the pairwise C-alpha RMSD matrix and the
medoid model (lowest mean RMSD to the others).
"""

from __future__ import annotations

from typing import Any, Dict

import numpy as np

from profa.analysis.ca_geometry import kappa_tau
from profa.analysis.compare import kabsch, rmsd
from profa.core.structure_data import build_pdb_data, get_protein_ca_atoms


def ensemble(loaded, max_models: int = 100, reference: str = 'mean') -> Dict[str, Any]:
    n_models = min(loaded.model_count, max_models)
    if n_models < 2:
        return {'error': 'one model only'}
    per_model, kappas = [], []
    for m in range(n_models):
        d = build_pdb_data(loaded, m)
        ca = {}
        for ch, atoms in get_protein_ca_atoms(d).items():
            for a in atoms:
                ca[(ch, f"{a['residue_id']}{a.get('insertion_code', '')}", a['residue_name'])] = a['coordinates']
        per_model.append(ca)
        kappas.append({(r['chain_id'], r['residue_id']): r['kappa'] for r in kappa_tau(d)})
    common = [k for k in per_model[0] if all(k in pm for pm in per_model[1:])]
    if len(common) < 3:
        return {'error': 'fewer than 3 C-alpha atoms common to all models'}
    X = np.array([[pm[k] for k in common] for pm in per_model], dtype=float)
    fitted = X.copy()
    target = X[0]
    for it in range(50 if reference == 'mean' else 1):
        for m in range(n_models):
            R, t = kabsch(X[m], target)
            fitted[m] = X[m] @ R + t
        new = fitted.mean(axis=0)
        if reference != 'mean' or (it > 0 and np.abs(new - target).max() < 1e-6):
            break
        target = new
    mean = fitted.mean(axis=0)
    rmsf = np.sqrt(((fitted - mean) ** 2).sum(axis=2).mean(axis=0))
    pair = np.zeros((n_models, n_models))
    for i in range(n_models):
        for j in range(i + 1, n_models):
            pair[i, j] = pair[j, i] = rmsd(X[i], X[j])
    medoid = int(np.argmin(pair.sum(axis=1)))
    rows = []
    for k, f in zip(common, rmsf):
        vals = [km.get((k[0], k[1])) for km in kappas]
        vals = [v for v in vals if v is not None]
        rows.append({'chain_id': k[0], 'residue_id': k[1], 'residue_name': k[2], 'rmsf': float(f),
                     'kappa_mean': float(np.mean(vals)) if len(vals) == n_models else None,
                     'kappa_sd': float(np.std(vals)) if len(vals) == n_models else None})
    iu = np.triu_indices(n_models, 1)
    return {'models': n_models, 'residues': len(common), 'rows': rows, 'pairwise_rmsd': pair,
            'mean_pairwise_rmsd': float(pair[iu].mean()), 'medoid_model': medoid + 1,
            'superposition': 'iterative to the mean' if reference == 'mean' else 'to model 1'}
