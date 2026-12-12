"""Version 1 accuracy audit: ProFA against independent tools, modified residues, deposited sequences and size limits."""

import gzip
import json
from pathlib import Path

import numpy as np
import pytest

from conftest import DATA
from profa.analysis import ca_geometry, flexibility, pockets, shape, surface
from profa.analysis.sequence import SequenceAnalyzer, deposited_sequences
from profa.analysis import sequence_extras
from profa.core.structure_data import build_pdb_data, get_protein_ca_atoms
from profa.io.loader import load_structure

KD = {'A': 1.8, 'R': -4.5, 'N': -3.5, 'D': -3.5, 'C': 2.5, 'Q': -3.5, 'E': -3.5, 'G': -0.4, 'H': -3.2, 'I': 4.5,
      'L': 3.8, 'K': -3.9, 'M': 1.9, 'F': 2.8, 'P': -1.6, 'S': -0.8, 'T': -0.7, 'W': -0.9, 'Y': -1.3, 'V': 4.2}
EXT = json.loads(gzip.decompress((Path(__file__).parent / 'reference' / 'external_v1audit.json.gz').read_bytes()))


def load(name):
    l = load_structure((DATA / name).read_bytes(), name)
    return l, build_pdb_data(l)


@pytest.mark.parametrize('pid', sorted(EXT['sasa']))
def test_sasa_equals_freesasa_protor(pid):
    l, d = load(f'{pid}.pdb.gz')
    total = surface.sasa(l, 0)['total']
    assert abs(total / EXT['sasa'][pid]['sr200'] - 1) < 1e-4            # same method and radii: identical
    assert abs(total / EXT['sasa'][pid]['lr'] - 1) < 0.01               # exact surface (Lee-Richards) within 1%


@pytest.mark.parametrize('pid', sorted(EXT['kappa']))
def test_kappa_equals_mdtraj_and_rg(pid):
    l, d = load(f'{pid}.pdb.gz')
    rows = {f"{r['chain_id']}:{r['residue_id']}": r['kappa'] for r in ca_geometry.kappa_tau(d)}
    ref = EXT['kappa'][pid]
    assert len(ref) >= 0.95 * len(rows)
    assert max(abs(rows[k] - v) for k, v in ref.items()) < 1e-3          # MDTraj works in single precision
    xyz = np.array([a['coordinates'] for ch in get_protein_ca_atoms(d).values() for a in ch])
    assert abs(shape.descriptors(xyz)['rg'] - EXT['rg_ca'][pid]) < 1e-3


def test_sequence_properties_equal_biopython_protparam():
    sa = SequenceAnalyzer()
    for key, ref in EXT['protparam'].items():
        seq = ref['sequence']
        assert abs(sa.chain_molecular_weight(seq) - ref['mw']) < 0.01, key
        assert abs(sa.isoelectric_point([seq]) - ref['pi']) < 1e-3, key
        props = sequence_extras.chain_properties(seq)
        gravy = sum(KD[c] for c in seq) / len(seq)                            # Kyte and Doolittle 1982, by hand
        assert abs(props['gravy'] - gravy) < 1e-9, key
        reduced = 5500 * seq.count('W') + 1490 * seq.count('Y')              # Pace et al. 1995 / ExPASy
        assert props['extinction_reduced'] == reduced and props['extinction_cystines'] == reduced + 125 * (seq.count('C') // 2), key
        x = {a: 100 * seq.count(a) / len(seq) for a in 'AVIL'}
        assert abs(props['aliphatic_index'] - (x['A'] + 2.9 * x['V'] + 3.9 * (x['I'] + x['L']))) < 1e-9, key   # Ikai 1980
        assert abs(props['instability_index'] - ref['instability']) < 1e-9, key


def test_deposited_sequence_includes_unmodelled_residues():
    l, d = load('1CRN.pdb.gz')
    dep = deposited_sequences(l.text, l.fmt)
    assert dep['A'] == d['chains'][0]['sequence']
    l2, d2 = load('1D3Z.cif.gz')
    seqs = SequenceAnalyzer().extract_sequences(d2, l2)
    assert seqs[0]['source'] == 'deposited sequence' and seqs[0]['analysed'] == seqs[0]['deposited']


def test_selenomethionine_counts_as_methionine():
    l0, d0 = load('2LZM.pdb.gz')
    l1, d1 = load('2LZM_MSE.pdb.gz')
    assert d1['chains'][0]['sequence'] == d0['chains'][0]['sequence']
    assert d1['chains'][0]['modified_residues'] and all(m.startswith('MSE') for m in d1['chains'][0]['modified_residues'])
    k0 = {r['residue_id']: r['kappa'] for r in ca_geometry.kappa_tau(d0)}
    k1 = {r['residue_id']: (r['kappa'], r['residue_name']) for r in ca_geometry.kappa_tau(d1)}
    assert k0.keys() == k1.keys() and all(abs(k0[k] - k1[k][0]) < 1e-9 for k in k0)
    assert any(name == 'MSE' for _, name in k1.values())
    ref = ca_geometry.load_reference()
    if ref:
        a0 = {r['residue_id']: r['kappa_percentile'] for r in ca_geometry.annotate(d0)['rows']}
        a1 = {r['residue_id']: r['kappa_percentile'] for r in ca_geometry.annotate(d1)['rows']}
        assert all(abs(a0[k] - a1[k]) < 1e-9 for k in a0)                # MSE ranked with the Met statistics
    assert SequenceAnalyzer().extract_sequences(d1, l1)[0]['analysed'] == SequenceAnalyzer().extract_sequences(d0, l0)[0]['analysed']


def test_sparse_network_models_equal_dense():
    l, d = load('1AKE.pdb.gz')
    old = flexibility.DENSE_GNM, flexibility.DENSE_ANM
    try:
        flexibility.DENSE_GNM = flexibility.DENSE_ANM = 10 ** 6
        gd, ad = flexibility.gnm(d), flexibility.anm(d)
        flexibility.DENSE_GNM = flexibility.DENSE_ANM = 0
        gs, as_ = flexibility.gnm(d), flexibility.anm(d)
    finally:
        flexibility.DENSE_GNM, flexibility.DENSE_ANM = old
    assert np.allclose([r['msf'] for r in gd['rows']], [r['msf'] for r in gs['rows']], rtol=1e-9)
    assert np.allclose(gd['eigenvalues'], gs['eigenvalues'], rtol=1e-8)
    assert np.allclose(ad['eigenvalues'], as_['eigenvalues'], rtol=1e-6)
    assert np.allclose(gd['cross_correlation'], gs['cross_correlation'], atol=1e-9)


def test_pocket_grid_adapts_instead_of_refusing():
    l, d = load('1HSG.pdb.gz')
    coarse = pockets.find_pockets(d, max_grid=20_000)
    assert coarse['pockets'] and coarse['spacing'] > 1.0
