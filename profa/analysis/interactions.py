"""
Non-covalent interactions and disulfide bonds, from heavy-atom geometry.

Definitions (all distances in A, heavy atoms only):
  disulfide      Cys SG - Cys SG <= 2.5 (ideal 2.04)
  hydrogen bond  backbone-backbone: DSSP electrostatic energy < -0.5 kcal/mol.
                 Other bonds: D...A <= 3.5 and acceptor angle >= 90; where the donor's
                 hydrogens are fixed by geometry they are placed and the Baker-Hubbard
                 criteria apply (H...A <= 2.5, D-H...A >= 120; Baker and Hubbard 1984);
                 rotatable donors (Ser, Thr, Tyr, Lys, Cys) use the angle X-D...A of 90-150.
  salt bridge    Asp OD1/OD2 or Glu OE1/OE2 - Lys NZ, Arg NE/NH1/NH2 or His ND1/NE2 <= 4.0
                 (Barlow and Thornton 1983; Kumar and Nussinov 2002)
  aromatic       Phe, Tyr, Trp (six-membered ring), His ring centroids <= 7.0
                 (Burley and Petsko 1985); parallel when the ring normals are within 30 degrees,
                 T-shaped beyond 60, otherwise offset
  cation-pi      Lys NZ or Arg CZ - aromatic ring centroid <= 6.0 (Gallivan and Dougherty 1999)
  hydrophobic    side-chain carbons of A, V, L, I, M, F, W, P, Y (not bonded to N or O) <= 4.5;
                 clusters are connected groups of residues with such contacts
"""

from __future__ import annotations

from collections import defaultdict
from typing import Any, Dict, List, Tuple

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree

from profa.core.structure_data import residue_label

SS_MAX = 2.5
HB_MAX = 3.5
HB_MIN_ANGLE = 90.0
SALT_MAX = 4.0
ARO_MAX = 7.0
CATION_PI_MAX = 6.0
HYDROPHOBIC_MAX = 4.5

ANION = {('ASP', 'OD1'), ('ASP', 'OD2'), ('GLU', 'OE1'), ('GLU', 'OE2')}
CATION = {('LYS', 'NZ'), ('ARG', 'NE'), ('ARG', 'NH1'), ('ARG', 'NH2'), ('HIS', 'ND1'), ('HIS', 'NE2')}
RINGS = {'PHE': ('CG', 'CD1', 'CD2', 'CE1', 'CE2', 'CZ'), 'TYR': ('CG', 'CD1', 'CD2', 'CE1', 'CE2', 'CZ'),
         'TRP': ('CD2', 'CE2', 'CE3', 'CZ2', 'CZ3', 'CH2'), 'HIS': ('CG', 'ND1', 'CD2', 'CE1', 'NE2')}
HYDROPHOBIC_CARBONS = {
    'ALA': {'CB'}, 'VAL': {'CB', 'CG1', 'CG2'}, 'LEU': {'CB', 'CG', 'CD1', 'CD2'},
    'ILE': {'CB', 'CG1', 'CG2', 'CD1'}, 'MET': {'CB', 'CG', 'CE'}, 'PRO': {'CB', 'CG'},
    'PHE': {'CB', 'CG', 'CD1', 'CD2', 'CE1', 'CE2', 'CZ'}, 'TRP': {'CB', 'CG', 'CD2', 'CE3', 'CZ2', 'CZ3', 'CH2'},
    'TYR': {'CB', 'CG', 'CD1', 'CD2', 'CE1', 'CE2'}}

# side-chain donors and acceptors with the heavy atom each one is bonded to (antecedent)
SC_DONORS = {('ARG', 'NE'): 'CD', ('ARG', 'NH1'): 'CZ', ('ARG', 'NH2'): 'CZ', ('ASN', 'ND2'): 'CG',
             ('GLN', 'NE2'): 'CD', ('HIS', 'ND1'): 'CG', ('HIS', 'NE2'): 'CD2', ('LYS', 'NZ'): 'CE',
             ('SER', 'OG'): 'CB', ('THR', 'OG1'): 'CB', ('TYR', 'OH'): 'CZ', ('TRP', 'NE1'): 'CD1',
             ('CYS', 'SG'): 'CB'}
SC_ACCEPTORS = {('ASP', 'OD1'): 'CG', ('ASP', 'OD2'): 'CG', ('GLU', 'OE1'): 'CD', ('GLU', 'OE2'): 'CD',
                ('ASN', 'OD1'): 'CG', ('GLN', 'OE1'): 'CD', ('HIS', 'ND1'): 'CG', ('HIS', 'NE2'): 'CD2',
                ('SER', 'OG'): 'CB', ('THR', 'OG1'): 'CB', ('TYR', 'OH'): 'CZ', ('MET', 'SD'): 'CG'}


def _residues(pdb_data: Dict[str, Any]):
    """Protein residues (standard amino acids) with heavy-atom coordinates, in model order."""
    protein = {c['chain_id'] for c in pdb_data.get('chains', []) if c.get('chain_type') == 'Protein'}
    res, index = [], {}
    for a in pdb_data.get('coordinates', {}).get('atoms', []):
        if not a.get('is_standard_residue') or a['chain_id'] not in protein:
            continue
        if (a.get('element') or a['atom_name'][:1]).upper() in ('H', 'D'):
            continue
        key = (a['chain_id'], residue_label(a))
        if key not in index:
            index[key] = len(res)
            res.append({'chain_id': key[0], 'residue_id': key[1], 'residue_name': a['residue_name'], 'atoms': {}})
        res[index[key]]['atoms'].setdefault(a['atom_name'], np.array(a['coordinates'], dtype=float))
    return res


def _tag(r):
    return {'chain_id': r['chain_id'], 'residue_id': r['residue_id'], 'residue_name': r['residue_name']}


def _angle(a, b, c) -> float:
    v1, v2 = a - b, c - b
    cos = np.dot(v1, v2) / (np.linalg.norm(v1) * np.linalg.norm(v2))
    return float(np.degrees(np.arccos(np.clip(cos, -1, 1))))


def _atom_table(res, select):
    """Flat arrays of atoms chosen by select(residue, atom_name) -> bool."""
    rows, xyz = [], []
    for k, r in enumerate(res):
        for name, p in r['atoms'].items():
            if select(r, name):
                rows.append((k, name)); xyz.append(p)
    return rows, np.array(xyz, dtype=float).reshape(-1, 3)


def disulfides(res) -> List[Dict[str, Any]]:
    rows, xyz = _atom_table(res, lambda r, n: r['residue_name'] == 'CYS' and n == 'SG')
    out = []
    if len(xyz) > 1:
        for i, j in sorted(cKDTree(xyz).query_pairs(SS_MAX)):
            a, b = res[rows[i][0]], res[rows[j][0]]
            out.append({'residue_1': _tag(a), 'residue_2': _tag(b), 'distance': float(np.linalg.norm(xyz[i] - xyz[j]))})
    return out


def salt_bridges(res) -> List[Dict[str, Any]]:
    an, axyz = _atom_table(res, lambda r, n: (r['residue_name'], n) in ANION)
    ca, cxyz = _atom_table(res, lambda r, n: (r['residue_name'], n) in CATION)
    best: Dict[Tuple[int, int], float] = {}
    if len(axyz) and len(cxyz):
        for i, near in enumerate(cKDTree(cxyz).query_ball_point(axyz, SALT_MAX)):
            for j in near:
                ra, rc = an[i][0], ca[j][0]
                d = float(np.linalg.norm(axyz[i] - cxyz[j]))
                if ra != rc and d < best.get((ra, rc), 99):
                    best[(ra, rc)] = d
    return [{'anion': _tag(res[a]), 'cation': _tag(res[c]), 'distance': d,
             'interchain': res[a]['chain_id'] != res[c]['chain_id']} for (a, c), d in sorted(best.items())]


def _ring(r):
    names = RINGS.get(r['residue_name'])
    if not names or not all(n in r['atoms'] for n in names):
        return None
    pts = np.array([r['atoms'][n] for n in names])
    centre = pts.mean(axis=0)
    normal = np.linalg.svd(pts - centre)[2][2]
    return centre, normal


def aromatic(res) -> Dict[str, List[Dict[str, Any]]]:
    rings = [(k, *_ring(r)) for k, r in enumerate(res) if r['residue_name'] in RINGS and _ring(r) is not None]
    stacks = []
    if len(rings) > 1:
        cen = np.array([x[1] for x in rings])
        for i, j in sorted(cKDTree(cen).query_pairs(ARO_MAX)):
            (ki, ci, ni), (kj, cj, nj) = rings[i], rings[j]
            ang = float(np.degrees(np.arccos(min(1.0, abs(np.dot(ni, nj))))))
            geometry = 'parallel' if ang <= 30 else ('T-shaped' if ang >= 60 else 'offset')
            stacks.append({'residue_1': _tag(res[ki]), 'residue_2': _tag(res[kj]),
                           'distance': float(np.linalg.norm(ci - cj)), 'angle': ang, 'geometry': geometry})
    cation_pi = []
    cats = [(k, r['atoms']['NZ'] if r['residue_name'] == 'LYS' else r['atoms']['CZ'])
            for k, r in enumerate(res) if (r['residue_name'] == 'LYS' and 'NZ' in r['atoms'])
            or (r['residue_name'] == 'ARG' and 'CZ' in r['atoms'])]
    for k, p in cats:
        for kr, c, _ in rings:
            if res[kr]['residue_name'] == 'HIS':
                continue
            d = float(np.linalg.norm(p - c))
            if d <= CATION_PI_MAX:
                cation_pi.append({'cation': _tag(res[k]), 'ring': _tag(res[kr]), 'distance': d})
    return {'stacking': stacks, 'cation_pi': cation_pi}


def hydrophobic_clusters(res) -> Dict[str, Any]:
    rows, xyz = _atom_table(res, lambda r, n: n in HYDROPHOBIC_CARBONS.get(r['residue_name'], ()))
    pairs = set()
    if len(xyz) > 1:
        for i, j in cKDTree(xyz).query_pairs(HYDROPHOBIC_MAX):
            a, b = rows[i][0], rows[j][0]
            if a != b:
                pairs.add((min(a, b), max(a, b)))
    members = sorted({k for p in pairs for k in p})
    clusters = []
    if pairs:
        idx = {k: n for n, k in enumerate(members)}
        a = np.array([idx[p[0]] for p in pairs]); b = np.array([idx[p[1]] for p in pairs])
        m = coo_matrix((np.ones(len(a)), (a, b)), shape=(len(members),) * 2)
        n, labels = connected_components(m, directed=False)
        groups = defaultdict(list)
        for k, lab in zip(members, labels):
            groups[lab].append(k)
        for g in sorted(groups.values(), key=len, reverse=True):
            clusters.append({'size': len(g), 'residues': [_tag(res[k]) for k in g]})
    return {'contacts': len(pairs), 'clusters': clusters}


def _backbone_hbonds(pdb_data) -> List[Tuple[Tuple[str, str], Tuple[str, str], float]]:
    """N-H(j) -> O=C(i) pairs from the DSSP energy, as used by profa.analysis.secondary."""
    from profa.analysis import secondary
    residues, X = secondary._backbone(pdb_data)
    n = len(residues)
    if n < 2:
        return []
    N, C, O = X['N'], X['C'], X['O']
    linked = np.zeros(n, dtype=bool)
    same = np.array([residues[k]['chain_id'] == residues[k - 1]['chain_id'] for k in range(1, n)])
    linked[1:] = same & (np.linalg.norm(N[1:] - C[:-1], axis=1) <= secondary.MAX_PEPTIDE_CN)
    H = N.copy()
    co = C[:-1] - O[:-1]
    co /= np.linalg.norm(co, axis=1)[:, None]
    H[1:] = np.where(linked[1:, None], N[1:] + co, N[1:])
    has_h = linked & np.array([r['residue_name'] != 'PRO' for r in residues])
    out = []
    pairs = cKDTree(X['CA']).query_pairs(secondary.CA_PAIR_CUTOFF, output_type='ndarray')
    if not len(pairs):
        return out
    both = np.vstack([pairs, pairs[:, ::-1]])
    i, j = both[:, 0], both[:, 1]
    keep = (np.abs(i - j) > 1) & has_h[j]
    i, j = i[keep], j[keep]
    d = lambda a, b: np.maximum(np.linalg.norm(a - b, axis=1), secondary.MIN_DISTANCE)
    e = secondary.Q1Q2F * (1 / d(O[i], N[j]) + 1 / d(C[i], H[j]) - 1 / d(O[i], H[j]) - 1 / d(C[i], N[j]))
    for a, b, en in zip(i, j, e):
        if en < secondary.HBOND_CUTOFF:
            out.append(((residues[b]['chain_id'], residues[b]['residue_id']),
                        (residues[a]['chain_id'], residues[a]['residue_id']), float(en)))
    return out


# donors whose hydrogens are fixed by geometry: (residue, atom) -> how to build them
# 'bisector': one H opposite the two bonded heavy atoms; 'amide': two H in the plane of (ref, C, N)
FIXED_H = {('ASN', 'ND2'): ('amide', 'CG', 'OD1'), ('GLN', 'NE2'): ('amide', 'CD', 'OE1'),
           ('ARG', 'NH1'): ('amide', 'CZ', 'NE'), ('ARG', 'NH2'): ('amide', 'CZ', 'NE'),
           ('ARG', 'NE'): ('bisector', 'CD', 'CZ'), ('TRP', 'NE1'): ('bisector', 'CD1', 'CE2'),
           ('HIS', 'ND1'): ('bisector', 'CG', 'CE1'), ('HIS', 'NE2'): ('bisector', 'CD2', 'CE1')}
NH_BOND = 1.01
HA_MAX = 2.5          # Baker and Hubbard 1984, as in MDTraj
DHA_MIN = 120.0
ROT_ANGLE = (90.0, 150.0)


def _unit(v):
    return v / np.linalg.norm(v)


def _place_h(a, b, c, dihedral, angle, bond):
    bc = _unit(c - b)
    n = _unit(np.cross(b - a, bc))
    m = np.cross(n, bc)
    ang, dih = np.radians(angle), np.radians(dihedral)
    return c + bond * (-np.cos(ang) * bc + np.sin(ang) * np.cos(dih) * m + np.sin(ang) * np.sin(dih) * n)


def _hydrogens(res, k, atom, prev_c):
    """Positions of hydrogens on a fixed-geometry donor, or None for rotatable donors."""
    r = res[k]; A = r['atoms']
    if atom == 'N':
        if prev_c is None or 'CA' not in A:
            return None
        return [A['N'] + NH_BOND * _unit(_unit(A['N'] - prev_c) + _unit(A['N'] - A['CA']))]
    rule = FIXED_H.get((r['residue_name'], atom))
    if rule is None or not all(x in A for x in rule[1:]):
        return None
    kind, x1, x2 = rule
    D = A[atom]
    if kind == 'bisector':
        return [D + NH_BOND * _unit(_unit(D - A[x1]) + _unit(D - A[x2]))]
    return [_place_h(A[x2], A[x1], D, dih, 120.0, NH_BOND) for dih in (0.0, 180.0)]


def hydrogen_bonds(pdb_data, res) -> List[Dict[str, Any]]:
    """
    Backbone-backbone bonds by DSSP energy. Bonds with a side-chain partner:
    donors with geometrically fixed hydrogens use Baker-Hubbard criteria on the
    placed hydrogen (H...A <= 2.5 A, D-H...A >= 120 degrees); rotatable donors
    (Ser, Thr, Tyr OH, Lys NZ, Cys SG) use D...A <= 3.5 A with the angle
    X-D...A between 90 and 150 degrees. The acceptor angle D...A-Y must be >= 90.
    """
    by_key = {(r['chain_id'], r['residue_id']): r for r in res}
    out = []
    for donor, acceptor, energy in _backbone_hbonds(pdb_data):
        rd, ra = by_key.get(donor), by_key.get(acceptor)
        if rd and ra:
            out.append({'donor': _tag(rd), 'donor_atom': 'N', 'acceptor': _tag(ra), 'acceptor_atom': 'O',
                        'distance': float(np.linalg.norm(rd['atoms']['N'] - ra['atoms']['O'])),
                        'type': 'backbone-backbone', 'method': 'DSSP energy', 'energy': energy})
    donors = []          # (residue index, atom, is_backbone, xyz, antecedent xyz, hydrogens or None)
    acceptors, axyz, aante = [], [], []
    for k, r in enumerate(res):
        A = r['atoms']
        prev_c = None
        if k > 0 and res[k - 1]['chain_id'] == r['chain_id'] and 'C' in res[k - 1]['atoms'] and 'N' in A \
                and np.linalg.norm(res[k - 1]['atoms']['C'] - A['N']) <= 2.5:
            prev_c = res[k - 1]['atoms']['C']
        if 'N' in A and 'CA' in A and r['residue_name'] != 'PRO':
            hs = _hydrogens(res, k, 'N', prev_c)
            if hs is not None:
                donors.append((k, 'N', True, A['N'], A['CA'], hs))
        if 'O' in A and 'C' in A:
            acceptors.append((k, 'O', True)); axyz.append(A['O']); aante.append(A['C'])
        if 'OXT' in A and 'C' in A:
            acceptors.append((k, 'OXT', True)); axyz.append(A['OXT']); aante.append(A['C'])
        for (name, atom), ante in SC_DONORS.items():
            if name == r['residue_name'] and atom in A and ante in A:
                donors.append((k, atom, False, A[atom], A[ante], _hydrogens(res, k, atom, None)))
        for (name, atom), ante in SC_ACCEPTORS.items():
            if name == r['residue_name'] and atom in A and ante in A:
                acceptors.append((k, atom, False)); axyz.append(A[atom]); aante.append(A[ante])
    if not donors or not acceptors:
        return out
    axyz = np.array(axyz)
    tree = cKDTree(axyz)
    for kd, dn, dbb, dx, dante, hs in donors:
        for j in tree.query_ball_point(dx, HB_MAX):
            ka, an, abb = acceptors[j]
            if (dbb and abb) or ka == kd:
                continue
            if _angle(dx, axyz[j], aante[j]) < HB_MIN_ANGLE:
                continue
            if hs is not None:
                ok = [h for h in hs if np.linalg.norm(h - axyz[j]) <= HA_MAX and _angle(dx, h, axyz[j]) >= DHA_MIN]
                if not ok:
                    continue
                method = 'placed hydrogen'
            else:
                ang = _angle(dante, dx, axyz[j])
                if not (ROT_ANGLE[0] <= ang <= ROT_ANGLE[1]):
                    continue
                method = 'heavy atoms (rotatable donor)'
            kind = 'side chain-side chain' if not dbb and not abb else 'backbone-side chain'
            out.append({'donor': _tag(res[kd]), 'donor_atom': dn, 'acceptor': _tag(res[ka]), 'acceptor_atom': an,
                        'distance': float(np.linalg.norm(dx - axyz[j])), 'type': kind, 'method': method,
                        'energy': None})
    return out


def analyse(pdb_data: Dict[str, Any]) -> Dict[str, Any]:
    res = _residues(pdb_data)
    hb = hydrogen_bonds(pdb_data, res)
    aro = aromatic(res)
    out = {'disulfides': disulfides(res), 'hydrogen_bonds': hb, 'salt_bridges': salt_bridges(res),
           'aromatic': aro['stacking'], 'cation_pi': aro['cation_pi'], 'hydrophobic': hydrophobic_clusters(res)}
    n = max(1, len(res))
    out['summary'] = {
        'residues': len(res),
        'disulfides': len(out['disulfides']),
        'hydrogen_bonds': len(hb),
        'backbone_hbonds': sum(h['type'] == 'backbone-backbone' for h in hb),
        'salt_bridges': len(out['salt_bridges']),
        'interchain_salt_bridges': sum(s['interchain'] for s in out['salt_bridges']),
        'aromatic': len(out['aromatic']), 'cation_pi': len(out['cation_pi']),
        'hydrophobic_contacts': out['hydrophobic']['contacts'],
        'largest_hydrophobic_cluster': out['hydrophobic']['clusters'][0]['size'] if out['hydrophobic']['clusters'] else 0,
        'hbonds_per_residue': len(hb) / n,
    }
    return out
