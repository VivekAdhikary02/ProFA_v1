"""
Solvent accessible surface area (SASA) by the Shrake-Rupley method
(Shrake A, Rupley JA. J Mol Biol 1973;79:351-371) as implemented in Biopython,
on protein heavy atoms of the analysed model, probe radius 1.4 A, with the ProtOr
atomic radii (Tsai J et al. J Mol Biol 1999;290:253-266), the default of FreeSASA
(Mitternacht S. F1000Research 2016;5:189). Each atom's radius depends on its residue and
atom name (1.42 to 1.88 A); the table in profa/data/protor_radii.json was read from FreeSASA.

Relative SASA divides a residue's SASA by the theoretical maximum of
Tien MZ et al. PLoS One 2013;8:e80635 (the 'Wilke' table in Biopython).
A residue with relative SASA below 0.20 is counted as buried (a common cut-off).
"""

from __future__ import annotations

from profa.core.structure_data import is_polymer_residue, parent_name

from typing import Any, Dict

from Bio.PDB.DSSP import residue_max_acc
from Bio.PDB.SASA import ShrakeRupley

import json
from pathlib import Path

MAX_ASA = residue_max_acc['Wilke']
PROTOR = json.loads((Path(__file__).resolve().parents[1] / 'data' / 'protor_radii.json').read_text(encoding='utf-8'))
ELEMENT_FALLBACK = {'C': 1.88, 'N': 1.64, 'O': 1.46, 'S': 1.77, 'SE': 1.90}   # atoms outside the table (ProtOr-like)
RADII = {f'R{r:.2f}': r for r in sorted({v for t in PROTOR.values() for v in t.values()} | set(ELEMENT_FALLBACK.values()))}
N_POINTS = 200
AA3 = {'ALA': 'A', 'ARG': 'R', 'ASN': 'N', 'ASP': 'D', 'CYS': 'C', 'GLN': 'Q', 'GLU': 'E', 'GLY': 'G',
       'HIS': 'H', 'ILE': 'I', 'LEU': 'L', 'LYS': 'K', 'MET': 'M', 'PHE': 'F', 'PRO': 'P', 'SER': 'S',
       'THR': 'T', 'TRP': 'W', 'TYR': 'Y', 'VAL': 'V'}
BURIED = 0.20
POLAR = {'N', 'O', 'S'}


def _subset(loaded, model_index: int, chains=None):
    from Bio.PDB import Structure, Model, Chain, Residue
    model = list(loaded.structure)[model_index]
    s = Structure.Structure('x'); m = Model.Model(0); s.add(m)
    for chain in model:
        if chains is not None and chain.id not in chains:
            continue
        c = Chain.Chain(chain.id); added = False
        for res in chain:
            if not is_polymer_residue(res) or parent_name(res.get_resname()) not in AA3:
                continue
            r = Residue.Residue(res.id, res.get_resname(), res.segid)
            for atom in res:
                if atom.element in ('H', 'D'):
                    continue
                if atom.is_disordered():
                    atom = atom.selected_child
                a = atom.copy()
                rad = PROTOR.get(parent_name(res.get_resname()), {}).get(atom.get_id()) or ELEMENT_FALLBACK.get((atom.element or 'C').upper(), 1.88)
                a.element = f'R{rad:.2f}'                 # the radius travels with the atom as its 'element' key
                a.protor_element = atom.element
                r.add(a)
            c.add(r); added = True
        if added:
            m.add(c)
    return s, m


def residue_sasa(loaded, model_index: int = 0, chains=None, n_points: int = N_POINTS) -> Dict[tuple, float]:
    """{(chain, residue label): SASA} for the chosen chains computed together."""
    s, m = _subset(loaded, model_index, chains)
    ShrakeRupley(probe_radius=1.40, n_points=n_points, radii_dict=RADII).compute(s, level='A')
    return {(ch.id, f"{r.id[1]}{r.id[2].strip()}"): sum(a.sasa for a in r) for ch in m for r in ch}


def sasa(loaded, model_index: int = 0, n_points: int = N_POINTS) -> Dict[str, Any]:
    """Per-residue SASA for standard amino acids of one model (hydrogens and waters ignored)."""
    s, m = _subset(loaded, model_index)
    ShrakeRupley(probe_radius=1.40, n_points=n_points, radii_dict=RADII).compute(s, level='A')
    rows, total, polar = [], 0.0, 0.0
    for chain in m:
        for res in chain:
            area = sum(a.sasa for a in res)
            pol = sum(a.sasa for a in res if getattr(a, 'protor_element', a.element) in POLAR)
            name = res.get_resname()
            rel = area / MAX_ASA[parent_name(name)] if parent_name(name) in MAX_ASA else None
            label = f"{res.id[1]}{res.id[2].strip()}"
            rows.append({'chain_id': chain.id, 'residue_id': label, 'residue_name': name,
                         'sasa': area, 'relative_sasa': rel,
                         'exposure': 'Buried' if rel is not None and rel < BURIED else 'Exposed'})
            total += area; polar += pol
    n = len(rows)
    return {'rows': rows, 'total': total, 'polar': polar, 'apolar': total - polar,
            'buried_fraction': (sum(r['exposure'] == 'Buried' for r in rows) / n) if n else 0.0,
            'method': 'Shrake-Rupley (Biopython), ProtOr radii, probe 1.4 A, %d points per atom; relative SASA from Tien et al. 2013' % n_points}
