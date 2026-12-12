"""Batch mode: one summary row per structure, for many uploaded files or IDs."""

from __future__ import annotations

import re
from typing import Any, Dict

from profa.analysis.angles import AngleAnalyzer
from profa.analysis.pipeline import structure_analyses
from profa.analysis.sequence import SequenceAnalyzer
from profa.core.structure_data import build_pdb_data


def summarise(loaded, name: str) -> Dict[str, Any]:
    d = build_pdb_data(loaded, 0)
    res = structure_analyses(loaded, d, 0, extended=False)
    ang = AngleAnalyzer().calculate_bond_angles(d)
    seqs = [s['analysed'] for s in SequenceAnalyzer().extract_sequences(d, loaded)]
    sa = SequenceAnalyzer()
    ca = res['ca_geometry']
    smallest = ang.get('smallest_angles') or []
    ss = res['secondary'].get('fractions', {})
    rama = res['ramachandran']
    from profa.analysis import shape
    sh = shape.shape(d).get('whole', {})
    row = {
        'Name': name, 'Structure ID': d.get('structure_id'), 'Method': re.sub(r'\b(nmr|epr)\b', lambda m: m.group(1).upper(), (d.get('experimental_method') or '').capitalize()) or None,
        'Resolution (Å)': d.get('resolution'), 'Models': loaded.model_count, 'Chains': len(d.get('chains', [])),
        'Residues': d.get('total_residues'), 'Molecular weight (Da)': sa.molecular_weight(seqs) if seqs else None,
        'pI': sa.isoelectric_point(seqs) if seqs else None,
        'Helix (%)': 100 * ss.get('H', 0), 'Strand (%)': 100 * ss.get('E', 0), 'Coil (%)': 100 * ss.get('C', 0),
        'Ramachandran favoured (%)': rama['percent']['Favoured'] if rama.get('n') else None,
        'Ramachandran outliers (%)': rama['percent']['Outlier'] if rama.get('n') else None,
        'Mean bond angle (°)': (ang.get('angle_statistics') or {}).get('mean_angle'),
        'Smallest bond angle (°)': smallest[0]['complementary_angle'] if smallest else None,
        'Smallest at': f"{smallest[0]['chain_id']}:{smallest[0]['residue_name']}{smallest[0]['residue_center']}" if smallest else None,
        'Unusual Cα angles': len(ca.get('flagged', [])),
        'Chain breaks': len(ang.get('chain_breaks', [])),
        'Rg (Å)': sh.get('rg'), 'Rg / Expected': sh.get('rg_ratio'),
        'SASA (Å²)': res['surface'].get('total') if 'error' not in res['surface'] else None,
    }
    return row
