"""
Ligand environment: for every hetero group other than water, the protein
residues within 4.0 A (any heavy-atom pair) and the contacts by kind:
  polar        ligand N/O - protein N/O <= 3.5 A (possible hydrogen bond)
  hydrophobic  ligand C - protein side-chain carbon <= 4.0 A
  ionic        ligand N/O - charged protein atom (Asp/Glu carboxylate, Lys NZ, Arg NE/NH, His ring N) <= 4.0 A
  metal        ligand metal or protein atom within 2.8 A of a metal ion
The share of the ligand's surface buried by the protein comes from SASA of the
ligand alone and in the complex (Shrake-Rupley, probe 1.4 A).
"""

from __future__ import annotations

from profa.core.structure_data import is_polymer_residue

from typing import Any, Dict, List

import numpy as np
from scipy.spatial import cKDTree

from profa.core.structure_data import residue_label

SITE_CUTOFF = 4.0
POLAR_MAX = 3.5
HYDROPHOBIC_MAX = 4.0
IONIC_MAX = 4.0
METAL_MAX = 2.8
NEAR = 12.0          # A, protein residues that can bury the ligand (for its SASA)
METALS = {'ZN', 'MG', 'CA', 'MN', 'FE', 'CO', 'NI', 'CU', 'NA', 'K', 'CD', 'HG'}
CHARGED = {('ASP', 'OD1'), ('ASP', 'OD2'), ('GLU', 'OE1'), ('GLU', 'OE2'), ('LYS', 'NZ'),
           ('ARG', 'NE'), ('ARG', 'NH1'), ('ARG', 'NH2'), ('HIS', 'ND1'), ('HIS', 'NE2')}
BACKBONE = {'N', 'CA', 'C', 'O', 'OXT'}


def _element(a):
    return (a.get('element') or a['atom_name'][:1]).upper()


def ligand_groups(pdb_data: Dict[str, Any]) -> List[Dict[str, Any]]:
    groups, index = [], {}
    for a in pdb_data.get('coordinates', {}).get('atoms', []):
        if a.get('is_standard_residue') or a.get('is_water') or _element(a) in ('H', 'D'):
            continue
        key = (a['chain_id'], residue_label(a), a['residue_name'])
        if key not in index:
            index[key] = len(groups)
            groups.append({'chain_id': key[0], 'residue_id': key[1], 'residue_name': key[2], 'atoms': []})
        groups[index[key]]['atoms'].append(a)
    return groups


def environment(loaded, pdb_data: Dict[str, Any], model_index: int = 0) -> List[Dict[str, Any]]:
    protein = [a for a in pdb_data.get('coordinates', {}).get('atoms', [])
               if a.get('is_standard_residue') and _element(a) not in ('H', 'D')]
    if not protein:
        return []
    pxyz = np.array([a['coordinates'] for a in protein], dtype=float)
    tree = cKDTree(pxyz)
    out = []
    for g in ligand_groups(pdb_data):
        lxyz = np.array([a['coordinates'] for a in g['atoms']], dtype=float)
        residues, contacts = {}, {'polar': 0, 'hydrophobic': 0, 'ionic': 0, 'metal': 0}
        is_metal_group = g['residue_name'] in METALS
        for la, near in zip(g['atoms'], tree.query_ball_point(lxyz, SITE_CUTOFF)):
            le = _element(la)
            for j in near:
                pa = protein[j]
                d = float(np.linalg.norm(np.array(la['coordinates']) - pxyz[j]))
                key = (pa['chain_id'], residue_label(pa))
                r = residues.setdefault(key, {'chain_id': key[0], 'residue_id': key[1],
                                              'residue_name': pa['residue_name'], 'min_distance': d, 'kinds': set()})
                r['min_distance'] = min(r['min_distance'], d)
                pe = _element(pa)
                if is_metal_group or le in METALS:
                    if d <= METAL_MAX:
                        contacts['metal'] += 1; r['kinds'].add('metal')
                    continue
                if le in 'NO' and pe in 'NO' and d <= POLAR_MAX:
                    contacts['polar'] += 1; r['kinds'].add('polar')
                if le in 'NO' and (pa['residue_name'], pa['atom_name']) in CHARGED and d <= IONIC_MAX:
                    contacts['ionic'] += 1; r['kinds'].add('ionic')
                if le == 'C' and pe == 'C' and pa['atom_name'] not in BACKBONE and d <= HYDROPHOBIC_MAX:
                    contacts['hydrophobic'] += 1; r['kinds'].add('hydrophobic')
        if not residues:
            continue
        buried = _buried_fraction(loaded, model_index, g)
        out.append({'chain_id': g['chain_id'], 'residue_id': g['residue_id'], 'residue_name': g['residue_name'],
                    'heavy_atoms': len(g['atoms']), 'contacts': contacts, 'buried_fraction': buried,
                    'residues': sorted(({**r, 'kinds': ', '.join(sorted(r['kinds'])) or 'contact'}
                                        for r in residues.values()), key=lambda r: r['min_distance'])})
    return out


def _buried_fraction(loaded, model_index, group):
    """1 - SASA(ligand in complex) / SASA(ligand alone)."""
    try:
        from Bio.PDB.SASA import ShrakeRupley
        from Bio.PDB import Structure, Model
        model = list(loaded.structure)[model_index]
        lig = None
        for chain in model:
            if chain.id != group['chain_id']:
                continue
            for res in chain:
                if f"{res.id[1]}{res.id[2].strip()}" == group['residue_id'] and res.get_resname() == group['residue_name']:
                    lig = res
        if lig is None:
            return None
        sr = ShrakeRupley()
        def heavy_copy(residues):
            s = Structure.Structure('s'); m = Model.Model(0); s.add(m)
            from Bio.PDB import Chain, Residue
            for k, res in enumerate(residues):
                c = Chain.Chain(f"c{k}"); r = Residue.Residue(res.id, res.get_resname(), res.segid)
                for atom in res:
                    if atom.element not in ('H', 'D'):
                        r.add((atom.selected_child if atom.is_disordered() else atom).copy())
                c.add(r); m.add(c)
            return s, m
        s1, m1 = heavy_copy([lig]); sr.compute(s1, level='A')
        alone = sum(a.sasa for a in m1.get_atoms())
        lig_xyz = np.array([a.coord for a in lig])
        prot = [r for ch in model for r in ch if is_polymer_residue(r)
                and np.min(np.linalg.norm(np.array([a.coord for a in r])[:, None] - lig_xyz[None], axis=2)) < NEAR]
        s2, m2 = heavy_copy([lig] + prot); sr.compute(s2, level='A')
        inside = sum(a.sasa for a in list(m2)[0].get_atoms())
        return float(1 - inside / alone) if alone > 0 else None
    except Exception:
        return None
