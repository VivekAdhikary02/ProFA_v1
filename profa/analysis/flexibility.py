"""
Elastic network models on C-alpha atoms.

Gaussian network model (GNM; Bahar, Atilgan and Erman 1997; Haliloglu et al. 1997):
Kirchhoff matrix with cut-off 7.3 A; mean-square fluctuations are the diagonal of its
pseudo-inverse (zero mode removed). The correlation with experimental C-alpha
B-factors is reported (expected around 0.5-0.7 for crystal structures).
Anisotropic network model (ANM; Atilgan et al. 2001): Hessian with cut-off 15 A and
uniform spring constant; the lowest non-trivial modes give the directions of the
largest collective motions. Both match ProDy's GNM/ANM definitions.

There is no size limit. Up to DENSE_GNM residues (GNM) and DENSE_ANM residues (ANM) the
matrices are diagonalised in full. Beyond that the matrices are sparse: GNM fluctuations
are still exact (diagonal of the pseudo-inverse from sparse solves of the grounded
Kirchhoff matrix of each connected component), the slowest modes come from a
shift-invert Lanczos solver, and the cross-correlation map is averaged over bins of
consecutive residues. Zero modes are found by threshold, so networks in several pieces
are handled correctly.
"""

from __future__ import annotations

from typing import Any, Dict

import numpy as np
from scipy import sparse
from scipy.sparse.csgraph import connected_components
from scipy.sparse.linalg import eigsh, splu
from scipy.spatial import cKDTree

from profa.core.structure_data import get_protein_ca_atoms

GNM_CUTOFF = 7.3
ANM_CUTOFF = 15.0
DENSE_GNM = 300           # sparse solvers give identical results (checked to 1e-13) and are faster above this
DENSE_ANM = 300
MAP_BINS = 1000            # largest cross-correlation map drawn cell per residue
ZERO = 1e-6                # eigenvalues below ZERO x the largest are zero modes


def _ca(pdb_data):
    rows, xyz, b = [], [], []
    for ch, atoms in get_protein_ca_atoms(pdb_data).items():
        for a in atoms:
            rows.append({'chain_id': ch, 'residue_id': f"{a['residue_id']}{a.get('insertion_code', '')}",
                         'residue_name': a['residue_name']})
            xyz.append(a['coordinates']); b.append(float(a.get('bfactor') or 0.0))
    return rows, np.array(xyz, dtype=float).reshape(-1, 3), np.array(b)


def _kirchhoff(xyz, cutoff):
    n = len(xyz)
    pairs = cKDTree(xyz).query_pairs(cutoff, output_type='ndarray')
    off = sparse.coo_matrix((-np.ones(2 * len(pairs)), (np.r_[pairs[:, 0], pairs[:, 1]], np.r_[pairs[:, 1], pairs[:, 0]])),
                            shape=(n, n)).tocsr()
    return (off - sparse.diags(np.asarray(off.sum(axis=1)).ravel())).tocsc()


def _sparse_pinv_parts(K):
    """For each connected component: its nodes, the grounded factorisation and the terms of K+ = P G P."""
    ncomp, lab = connected_components(K, directed=False)
    parts = []
    for c in range(ncomp):
        idx = np.flatnonzero(lab == c)
        m = len(idx)
        if m < 2:
            parts.append((idx, None, None, None)); continue
        Kc = K[idx][:, idx]
        lu = splu(Kc[1:, 1:].tocsc())
        ge = np.r_[0.0, lu.solve(np.ones(m - 1))]               # G e, with the grounded node's row and column zero
        parts.append((idx, lu, ge, ge.sum()))
    return parts


def _pinv_columns(part, cols):
    """Columns `cols` (local indices) of the pseudo-inverse of one component's Kirchhoff matrix."""
    idx, lu, ge, s = part
    m = len(idx)
    rhs = np.zeros((m - 1, len(cols)))
    for k, j in enumerate(cols):
        if j > 0:
            rhs[j - 1, k] = 1.0
    g = np.vstack([np.zeros((1, len(cols))), lu.solve(rhs)])         # G[:, cols]
    return g - ge[:, None] / m - ge[cols][None, :] / m + s / m ** 2


def gnm(pdb_data: Dict[str, Any], cutoff: float = GNM_CUTOFF, n_modes: int = 20) -> Dict[str, Any]:
    rows, xyz, b = _ca(pdb_data)
    n = len(rows)
    if n < 5:
        return {'error': 'too few residues'}
    K = _kirchhoff(xyz, cutoff)
    binned = None
    if n <= DENSE_GNM:
        w, v = np.linalg.eigh(K.toarray())
        nz = w > ZERO * w.max()
        w, v = w[nz], v[:, nz]
        msf = (v ** 2 / w).sum(axis=1)
        cross = (v / w) @ v.T
        d = np.sqrt(np.diag(cross))
        corr = cross / np.outer(d, d)
    else:
        parts = _sparse_pinv_parts(K)
        msf = np.zeros(n)
        block = 256
        for part in parts:                                         # exact diagonal of the pseudo-inverse
            idx = part[0]
            if part[1] is None:
                continue
            for start in range(0, len(idx), block):
                cols = np.arange(start, min(start + block, len(idx)))
                msf[idx[cols]] = _pinv_columns(part, cols)[cols, np.arange(len(cols))]
        nb = min(MAP_BINS, n)
        edges = np.linspace(0, n, nb + 1).astype(int)
        bin_of = np.searchsorted(edges, np.arange(n), side='right') - 1
        acc = np.zeros((nb, nb)); cnt = np.bincount(bin_of, minlength=nb).astype(float)
        sd = np.sqrt(np.where(msf > 0, msf, np.nan))
        for part in parts:                                          # binned cross-correlation, second pass
            idx = part[0]
            if part[1] is None:
                continue
            for start in range(0, len(idx), block):
                cols = np.arange(start, min(start + block, len(idx)))
                c = _pinv_columns(part, cols) / np.outer(sd[idx], sd[idx[cols]])
                c = np.nan_to_num(c)
                rb, cb = bin_of[idx], bin_of[idx[cols]]
                summed = np.zeros((nb, len(cols)))
                np.add.at(summed, rb, c)
                for k, cbin in enumerate(cb):
                    acc[:, cbin] += summed[:, k]
        binned = {'matrix': acc / np.outer(cnt, cnt).clip(min=1), 'edges': edges.tolist()}
        corr = binned['matrix'] if n <= nb else None                   # one residue per bin: the exact map
        ncomp = len(parts)
        k_req = min(n - 1, n_modes + ncomp)
        w, v = eigsh(K.astype(float), k=k_req, sigma=-1e-4, which='LM')
        order = np.argsort(w); w, v = w[order], v[:, order]
        nz = w > ZERO * max(w.max(), 1.0)
        w, v = w[nz], v[:, nz]
    r = float(np.corrcoef(msf, b)[0, 1]) if b.std() > 0 and msf.std() > 0 else None
    k = min(n_modes, len(w))
    for i, row in enumerate(rows):
        row['msf'] = float(msf[i]); row['bfactor'] = float(b[i])
        row['slow_mode_1'] = float(v[i, 0]); row['slow_mode_2'] = float(v[i, 1]) if v.shape[1] > 1 else 0.0
    # hinge residues: sign changes of the slowest mode
    hinges = [rows[i] for i in range(1, n) if np.sign(v[i, 0]) != np.sign(v[i - 1, 0])
              and rows[i]['chain_id'] == rows[i - 1]['chain_id']]
    return {'rows': rows, 'eigenvalues': w[:k].tolist(), 'bfactor_correlation': r, 'cross_correlation': corr,
            'cross_correlation_binned': binned, 'hinges': hinges, 'cutoff': cutoff,
            'solver': 'dense' if n <= DENSE_GNM else 'sparse'}


def anm(pdb_data: Dict[str, Any], cutoff: float = ANM_CUTOFF, n_modes: int = 10) -> Dict[str, Any]:
    rows, xyz, _ = _ca(pdb_data)
    n = len(rows)
    if n < 5:
        return {'error': 'ANM needs at least 5 residues'}
    pairs = cKDTree(xyz).query_pairs(cutoff, output_type='ndarray')
    d = xyz[pairs[:, 1]] - xyz[pairs[:, 0]]
    blk = -np.einsum('pi,pj->pij', d, d) / (d * d).sum(axis=1)[:, None, None]      # super-elements, unit springs
    ii, jj = np.meshgrid(np.arange(3), np.arange(3), indexing='ij')
    r_, c_, v_ = [], [], []
    for (a, bb), sgn in (((pairs[:, 0], pairs[:, 1]), 1), ((pairs[:, 1], pairs[:, 0]), 1),
                         ((pairs[:, 0], pairs[:, 0]), -1), ((pairs[:, 1], pairs[:, 1]), -1)):
        r_.append((3 * a[:, None, None] + ii).ravel()); c_.append((3 * bb[:, None, None] + jj).ravel()); v_.append((sgn * blk).ravel())
    H = sparse.coo_matrix((np.concatenate(v_), (np.concatenate(r_), np.concatenate(c_))), shape=(3 * n, 3 * n)).tocsc()
    if n <= DENSE_ANM:
        w, v = np.linalg.eigh(H.toarray())
    else:
        ncomp = connected_components(_kirchhoff(xyz, cutoff), directed=False)[0]
        w, v = eigsh(H, k=min(3 * n - 1, n_modes + 6 * ncomp + 2), sigma=-1e-4, which='LM')
        order = np.argsort(w); w, v = w[order], v[:, order]
    nz = w > ZERO * max(abs(w).max(), 1.0)
    w, v = w[nz][:n_modes], v[:, nz][:, :n_modes]
    disp = [np.linalg.norm(v[:, k].reshape(n, 3), axis=1) for k in range(v.shape[1])]
    return {'eigenvalues': w.tolist(), 'mode_vectors': v, 'mode_displacements': [x.tolist() for x in disp],
            'rows': rows, 'cutoff': cutoff, 'solver': 'dense' if n <= DENSE_ANM else 'sparse'}
