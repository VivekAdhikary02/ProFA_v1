"""
Further sequence properties, per protein chain, as reported by ExPASy ProtParam
(Gasteiger et al. 2005), computed with Biopython's ProteinAnalysis where it exists:

  GRAVY, grand average of hydropathy (Kyte and Doolittle 1982)
  instability index (Guruprasad, Reddy and Pandit 1990); above 40 suggests instability
  aliphatic index (Ikai 1980): X(Ala) + 2.9 X(Val) + 3.9 (X(Ile) + X(Leu)), mole percent
  aromaticity (Lobry and Gautier 1994): fraction of F, W and Y
  molar extinction coefficient at 280 nm in water (Pace et al. 1995):
      5500 W + 1490 Y (+125 per cystine), and Abs 0.1% = coefficient / mass
  hydropathy profile: Kyte-Doolittle scale, sliding window (default 9)
Charge against pH uses ProFA's Bjellqvist pKa values (profa.analysis.sequence).
Residues outside the 20 standard amino acids are left out of these values.
"""

from __future__ import annotations

from typing import Any, Dict, List

import numpy as np
from Bio.SeqUtils.ProtParam import ProteinAnalysis
from Bio.SeqUtils.ProtParamData import kd

from profa.analysis.sequence import SequenceAnalyzer

STANDARD = set('ACDEFGHIKLMNPQRSTVWY')


def aliphatic_index(seq: str) -> float:
    n = len(seq)
    if not n:
        return 0.0
    x = {aa: 100.0 * seq.count(aa) / n for aa in 'AVIL'}
    return x['A'] + 2.9 * x['V'] + 3.9 * (x['I'] + x['L'])


def chain_properties(seq: str) -> Dict[str, Any]:
    clean = ''.join(c for c in seq if c in STANDARD)
    if len(clean) < 2:
        return {}
    pa = ProteinAnalysis(clean)
    reduced, cystines = pa.molar_extinction_coefficient()
    mass = SequenceAnalyzer.chain_molecular_weight(seq)
    return {'length': len(seq), 'gravy': pa.gravy(), 'instability_index': pa.instability_index(),
            'stable': pa.instability_index() <= 40, 'aliphatic_index': aliphatic_index(clean),
            'aromaticity': pa.aromaticity(), 'extinction_reduced': reduced,
            'extinction_cystines': cystines, 'abs01_reduced': reduced / mass if mass else None,
            'abs01_cystines': cystines / mass if mass else None, 'nonstandard': len(seq) - len(clean)}


def hydropathy_profile(seq: str, window: int = 9) -> List[float]:
    vals = [kd.get(c, 0.0) for c in seq]
    if len(vals) < window:
        return []
    k = np.ones(window) / window
    return np.convolve(vals, k, mode='valid').tolist()


def charge_curve(chain_sequences, ph_values=None) -> Dict[str, List[float]]:
    ph = list(np.round(np.arange(0, 14.01, 0.1), 2)) if ph_values is None else list(ph_values)
    return {'ph': ph, 'charge': [SequenceAnalyzer.net_charge(chain_sequences, p) for p in ph]}


def analyse(sequences: List[Dict[str, Any]]) -> Dict[str, Any]:
    chains = {s['chain_id']: s.get('analysed') or s['sequence'] for s in sequences if s.get('sequence')}
    return {'chains': {ch: chain_properties(seq) for ch, seq in chains.items()},
            'hydropathy': {ch: hydropathy_profile(seq) for ch, seq in chains.items()},
            'charge_curve': charge_curve(list(chains.values()))}
