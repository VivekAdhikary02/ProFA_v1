"""
Chain-chain interfaces: buried surface area and interface residues.

For each pair of protein chains in contact (heavy atoms within 4.5 A), the
buried surface area is BSA = SASA(A) + SASA(B) - SASA(A+B), with SASA by
Shrake-Rupley (probe 1.4 A, see profa.analysis.surface). A residue belongs
to the interface when it loses more than 1 A^2 on complex formation.
The interface area often quoted is half the BSA (per side).
"""

from __future__ import annotations

from typing import Any, Dict, List

from profa.analysis import surface
from profa.analysis.contacts import interchain_contacts

MIN_DELTA = 1.0


def interfaces(loaded, pdb_data: Dict[str, Any], model_index: int = 0, max_pairs: int = 30) -> List[Dict[str, Any]]:
    pairs = interchain_contacts(pdb_data)[:max_pairs]
    if not pairs:
        return []
    single = {}
    for ch in {c for p in pairs for c in (p['chain_a'], p['chain_b'])}:
        single.update(surface.residue_sasa(loaded, model_index, {ch}))
    out = []
    names = {(a['chain_id'], f"{a['residue_id']}{a.get('insertion_code', '')}"): a['residue_name']
             for a in pdb_data['coordinates']['atoms']}
    for p in pairs:
        a, b = p['chain_a'], p['chain_b']
        cpx = surface.residue_sasa(loaded, model_index, {a, b})
        sa = sum(v for k, v in single.items() if k[0] == a)
        sb = sum(v for k, v in single.items() if k[0] == b)
        sab = sum(cpx.values())
        residues = []
        for key, v in cpx.items():
            delta = single.get(key, v) - v
            if delta > MIN_DELTA:
                residues.append({'chain_id': key[0], 'residue_id': key[1], 'residue_name': names.get(key, ''),
                                 'sasa_alone': single.get(key, v), 'sasa_complex': v, 'buried': delta})
        out.append({'chain_a': a, 'chain_b': b, 'sasa_a': sa, 'sasa_b': sb, 'sasa_complex': sab,
                    'buried_surface_area': sa + sb - sab, 'interface_area': (sa + sb - sab) / 2,
                    'residues_a': sum(r['chain_id'] == a for r in residues),
                    'residues_b': sum(r['chain_id'] == b for r in residues),
                    'residues': residues, 'residue_pairs_in_contact': p['residue_pairs']})
    return out
