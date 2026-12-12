"""
Pocket detection by grid buriedness, after LIGSITE (Hendlich, Rippmann and
Barnickel, J Mol Graph Model 1997;15:359-363).

1. A 1 A grid covers the protein's heavy atoms plus a margin (for very large
   structures the spacing grows just enough to keep the grid under about 6 million
   points; the spacing used is reported). Points within the van der Waals radius plus
   0.5 A of an atom are protein; others are solvent.
2. For each solvent point, ProFA scans the 7 directions LIGSITE uses (the three axes and
   the four cube diagonals). A direction counts when protein lies on both sides
   of the point along that line (a protein-solvent-protein event).
3. Solvent points with at least MIN_PSP events (default 5 of 7) are pocket points.
4. Pocket points are clustered by face adjacency; clusters smaller than
   MIN_VOLUME A^3 are dropped. Pockets are ranked by volume.
Lining residues are those with a heavy atom within 4 A of a pocket point.
"""

from __future__ import annotations

from typing import Any, Dict, List

import numpy as np
from scipy import ndimage
from scipy.spatial import cKDTree

from profa.core.structure_data import residue_label

SPACING = 1.0
MARGIN = 5.0
PROBE_PAD = 0.5
MIN_PSP = 5
MIN_VOLUME = 30
MAX_SCAN = 10.0          # A searched along each direction
VDW = {'C': 1.7, 'N': 1.55, 'O': 1.52, 'S': 1.8}
DIRECTIONS = [(1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 1), (1, 1, -1), (1, -1, 1), (-1, 1, 1)]


def _protein_atoms(pdb_data):
    atoms = [a for a in pdb_data.get('coordinates', {}).get('atoms', [])
             if a.get('is_standard_residue') and (a.get('element') or a['atom_name'][:1]).upper() not in ('H', 'D')]
    return atoms, np.array([a['coordinates'] for a in atoms], dtype=float).reshape(-1, 3)


def find_pockets(pdb_data: Dict[str, Any], max_pockets: int = 10, max_grid: int = 6_000_000) -> Dict[str, Any]:
    atoms, xyz = _protein_atoms(pdb_data)
    if len(atoms) < 20:
        return {'pockets': [], 'note': 'too few protein atoms'}
    lo = xyz.min(axis=0) - MARGIN
    extent = xyz.max(axis=0) + MARGIN - lo
    spacing = SPACING
    if np.prod(np.ceil(extent / spacing) + 1) > max_grid:          # large structure: coarser grid, never a refusal
        spacing = float(np.ceil(10 * SPACING * (np.prod(np.ceil(extent / SPACING) + 1) / max_grid) ** (1 / 3)) / 10)
    shape = np.ceil(extent / spacing).astype(int) + 1
    grid_pts = np.stack(np.meshgrid(*[np.arange(n) for n in shape], indexing='ij'), axis=-1).reshape(-1, 3)
    coords = lo + grid_pts * spacing
    tree = cKDTree(xyz)
    radii = np.array([VDW.get((a.get('element') or a['atom_name'][:1]).upper(), 1.7) for a in atoms])
    occupied = np.zeros(len(coords), dtype=bool)
    for r in np.unique(radii):
        sub = cKDTree(xyz[radii == r])
        d, _ = sub.query(coords, distance_upper_bound=r + PROBE_PAD)
        occupied |= np.isfinite(d)
    prot = occupied.reshape(shape)
    steps = max(1, int(round(MAX_SCAN / spacing)))
    psp = np.zeros(shape, dtype=np.int8)
    for dvec in DIRECTIONS:
        fwd = np.zeros(shape, dtype=bool); bwd = np.zeros(shape, dtype=bool)
        for k in range(1, steps + 1):
            fwd |= _shift(prot, dvec, k)
            bwd |= _shift(prot, dvec, -k)
        psp += (fwd & bwd & ~prot).astype(np.int8)
    pocket = (psp >= MIN_PSP) & ~prot
    labels, n = ndimage.label(pocket)
    if n == 0:
        return {'pockets': [], 'note': 'no pockets found'}
    sizes = ndimage.sum(pocket, labels, index=np.arange(1, n + 1))
    order = np.argsort(sizes)[::-1]
    pockets: List[Dict[str, Any]] = []
    flat_labels = labels.reshape(-1)
    for rank, idx in enumerate(order[:max_pockets], start=1):
        if sizes[idx] * spacing ** 3 < MIN_VOLUME:
            break
        pts = coords[flat_labels == idx + 1]
        lining = {}
        for near in tree.query_ball_point(pts, 4.0):
            for j in near:
                a = atoms[j]
                lining[(a['chain_id'], residue_label(a))] = a['residue_name']
        buried = psp.reshape(-1)[flat_labels == idx + 1].mean()
        pockets.append({'rank': rank, 'volume': float(sizes[idx] * spacing ** 3), 'centre': pts.mean(axis=0).tolist(),
                        'mean_buriedness': float(buried), 'points': pts,
                        'residues': [{'chain_id': c, 'residue_id': r, 'residue_name': nm}
                                     for (c, r), nm in sorted(lining.items(), key=lambda x: (x[0][0], _num(x[0][1])))]})
    return {'pockets': pockets, 'spacing': spacing,
            'method': f'LIGSITE-style grid buriedness (Hendlich et al. 1997), {spacing:g} A grid, {MIN_PSP} of 7 directions'}


def _num(label: str) -> float:
    digits = ''.join(ch for ch in label if ch.isdigit() or ch == '-')
    try:
        return float(digits)
    except ValueError:
        return 0.0


def _shift(a: np.ndarray, d, k: int) -> np.ndarray:
    """a shifted by k steps along direction d (no wrap-around)."""
    out = np.zeros_like(a)
    src, dst = [], []
    for axis, step in enumerate(d):
        s = step * k
        n = a.shape[axis]
        if s >= 0:
            src.append(slice(0, n - s)); dst.append(slice(s, n))
        else:
            src.append(slice(-s, n)); dst.append(slice(0, n + s))
    out[tuple(dst)] = a[tuple(src)]
    return out
