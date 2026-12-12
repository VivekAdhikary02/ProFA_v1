"""
Backbone dihedrals (phi, psi, omega) and Ramachandran validation against the
MolProbity Top8000 contours (Williams et al., Protein Sci 2018;27:293-315;
grids CC BY 4.0, Richardson Lab, Duke University).

Residue classes follow MolProbity: glycine; proline split into cis (|omega| < 30)
and trans; pre-proline (residue before a proline, not Gly or Pro); Ile/Val;
general. A residue is favoured when its interpolated contour value is at least
2 %, an outlier below the class allowed cut-off, otherwise allowed.
"""

from __future__ import annotations

from profa.core.structure_data import parent_name

from functools import lru_cache
from pathlib import Path
from typing import Any, Dict, List

import numpy as np

from profa.analysis.angles import MAX_PEPTIDE_CN
from profa.core.structure_data import residue_label

GRID_FILE = Path(__file__).resolve().parents[1] / 'data' / 'rama8000.npz'
FAVOURED = 0.02
ALLOWED = {'general': 0.0005, 'glycine': 0.001, 'ileval': 0.001,
           'prepro': 0.001, 'transpro': 0.001, 'cispro': 0.002}
CLASS_LABELS = {'general': 'General', 'glycine': 'Glycine', 'ileval': 'Ile/Val',
                'prepro': 'Pre-proline', 'transpro': 'Trans-proline', 'cispro': 'Cis-proline'}


@lru_cache(maxsize=1)
def load_grids() -> Dict[str, np.ndarray]:
    with np.load(GRID_FILE) as z:
        return {k: z[k] for k in z.files}


def dihedral(p0, p1, p2, p3) -> float:
    b0, b1, b2 = p0 - p1, p2 - p1, p3 - p2
    b1n = b1 / np.linalg.norm(b1)
    v = b0 - np.dot(b0, b1n) * b1n
    w = b2 - np.dot(b2, b1n) * b1n
    return float(np.degrees(np.arctan2(np.dot(np.cross(b1n, v), w), np.dot(v, w))))


def contour_value(grid: np.ndarray, phi: float, psi: float) -> float:
    """Bilinear interpolation between cell centres at -179, -177, ..., 179 (wrapping)."""
    x = (phi + 179.0) / 2.0
    y = (psi + 179.0) / 2.0
    x0, y0 = int(np.floor(x)), int(np.floor(y))
    fx, fy = x - x0, y - y0
    i0, i1, j0, j1 = x0 % 180, (x0 + 1) % 180, y0 % 180, (y0 + 1) % 180
    return float(grid[i0, j0] * (1 - fx) * (1 - fy) + grid[i1, j0] * fx * (1 - fy)
                 + grid[i0, j1] * (1 - fx) * fy + grid[i1, j1] * fx * fy)


def backbone_residues(pdb_data: Dict[str, Any]) -> Dict[str, List[Dict[str, Any]]]:
    protein = {c['chain_id'] for c in pdb_data.get('chains', []) if c.get('chain_type') == 'Protein'}
    chains: Dict[str, List[Dict[str, Any]]] = {}
    index = {}
    for atom in pdb_data.get('coordinates', {}).get('atoms', []):
        if not atom.get('is_standard_residue') or atom['chain_id'] not in protein:
            continue
        key = (atom['chain_id'], residue_label(atom))
        if key not in index:
            row = {'chain_id': atom['chain_id'], 'residue_id': key[1], 'residue_name': atom['residue_name'], 'atoms': {}}
            chains.setdefault(atom['chain_id'], []).append(row)
            index[key] = row
        index[key]['atoms'].setdefault(atom['atom_name'], np.array(atom['coordinates'], dtype=float))
    return chains


def _bonded(a, b) -> bool:
    return 'C' in a['atoms'] and 'N' in b['atoms'] and \
        float(np.linalg.norm(b['atoms']['N'] - a['atoms']['C'])) <= MAX_PEPTIDE_CN


def backbone_dihedrals(pdb_data: Dict[str, Any]) -> List[Dict[str, Any]]:
    out = []
    for chain_id, res in backbone_residues(pdb_data).items():
        for i, r in enumerate(res):
            A = r['atoms']
            if not all(n in A for n in ('N', 'CA', 'C')):
                continue
            prev = res[i - 1] if i > 0 and _bonded(res[i - 1], r) else None
            nxt = res[i + 1] if i + 1 < len(res) and _bonded(r, res[i + 1]) else None
            phi = dihedral(prev['atoms']['C'], A['N'], A['CA'], A['C']) if prev else None
            psi = dihedral(A['N'], A['CA'], A['C'], nxt['atoms']['N']) if nxt else None
            omega = (dihedral(prev['atoms']['CA'], prev['atoms']['C'], A['N'], A['CA'])
                     if prev and 'CA' in prev['atoms'] else None)   # omega of the peptide before residue i
            out.append({'chain_id': chain_id, 'residue_id': r['residue_id'], 'residue_name': r['residue_name'],
                        'phi': phi, 'psi': psi, 'omega': omega,
                        'next_residue_name': nxt['residue_name'] if nxt else None})
    return out


def rama_class(row: Dict[str, Any]) -> str:
    name = parent_name(row['residue_name'])        # modified residues take their parent's class
    if name == 'GLY':
        return 'glycine'
    if name == 'PRO':
        return 'cispro' if row['omega'] is not None and abs(row['omega']) < 30 else 'transpro'
    if parent_name(row.get('next_residue_name') or '') == 'PRO':
        return 'prepro'
    if name in ('ILE', 'VAL'):
        return 'ileval'
    return 'general'


def ramachandran(pdb_data: Dict[str, Any]) -> Dict[str, Any]:
    grids = load_grids()
    rows = []
    for r in backbone_dihedrals(pdb_data):
        if r['phi'] is None or r['psi'] is None:
            continue
        cls = rama_class(r)
        value = contour_value(grids[cls], r['phi'], r['psi'])
        r.update({'rama_class': cls, 'contour': value,
                  'evaluation': 'Favoured' if value >= FAVOURED else ('Allowed' if value >= ALLOWED[cls] else 'Outlier')})
        rows.append(r)
    n = len(rows)
    count = {e: sum(r['evaluation'] == e for r in rows) for e in ('Favoured', 'Allowed', 'Outlier')}
    cis = [r for r in backbone_dihedrals(pdb_data) if r['omega'] is not None and abs(r['omega']) < 30]
    return {'rows': rows, 'n': n, 'counts': count,
            'percent': {k: (100.0 * v / n if n else 0.0) for k, v in count.items()},
            'outliers': [r for r in rows if r['evaluation'] == 'Outlier'],
            'cis_peptides': [{'chain_id': r['chain_id'], 'residue_id': r['residue_id'],
                              'residue_name': r['residue_name'], 'omega': r['omega']} for r in cis],
            'reference': 'MolProbity Top8000 contours (Williams et al. 2018), CC BY 4.0, Richardson Lab'}
