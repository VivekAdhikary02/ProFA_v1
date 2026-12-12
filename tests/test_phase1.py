"""
Phase 1 gate: version 1 reproduces every value of the current build, reads
mmCIF identically to PDB, handles all models and detects chain breaks.
"""
import gzip
import math
import os

import pytest

from conftest import IDS, raw
from profa.analysis.angles import AngleAnalyzer
from profa.analysis.distances import DistanceAnalyzer
from profa.analysis.geometry import StructuralAnalyzer, select_atoms
from profa.analysis.sequence import SequenceAnalyzer
from profa.core.export import chain_pdb, hetatm_records
from profa.core.structure_data import build_pdb_data
from profa.io.loader import detect_format, load_structure


def run_all(loaded, model_index=0, skip_breaks=False):
    d = build_pdb_data(loaded, model_index)
    seqs = SequenceAnalyzer().extract_sequences(d)
    return d, {
        'geometry': StructuralAnalyzer().analyze_geometry(d),
        'angles': AngleAnalyzer().calculate_bond_angles(d, skip_chain_breaks=skip_breaks),
        'distances': DistanceAnalyzer().calculate_ca_distances(d),
        'sequences': seqs,
        'phys': SequenceAnalyzer().analyze_physicochemical([s['sequence'] for s in seqs])['properties'],
        'hetatm': hetatm_records(loaded, d),
    }


@pytest.mark.parametrize("pid", IDS)
def test_reproduces_current_build_exactly(pid, reference):
    ref = reference[pid]
    loaded = load_structure(raw(f"{pid}.pdb.gz"), f"{pid}.pdb.gz")
    d, r = run_all(loaded)
    for key, value in ref['header'].items():
        assert d.get(key) == value, key
    # version 1 adds each chain's modified residues (none in these structures)
    assert [{k: v for k, v in c.items() if k != 'modified_residues'} for c in d['chains']] == ref['chains']
    for key, value in ref['geometry'].items():
        assert r['geometry'][key] == value, key
    assert [[a['chain_id'], a['residue_center'], a['residue_name'], a['complementary_angle']]
            for a in r['angles']['bond_angles']] == ref['angles']
    assert {k: float(v) for k, v in r['angles']['angle_statistics'].items()} == ref['angle_statistics']
    assert [[a['chain_id'], a['residue_center'], a['complementary_angle']]
            for a in r['angles']['smallest_angles']] == ref['smallest_angles']
    assert [[x['chain_id'], x['from_residue'], x['to_residue'], x['distance_angstrom']]
            for x in r['distances']['all_distances']] == ref['distances']
    assert [[s['chain_id'], s['sequence']] for s in r['sequences']] == ref['sequences']
    for key, value in ref['physicochemical'].items():
        got = r['phys'][key]
        if key == 'molecular_weight':             # version 1 uses IUPAC average masses instead of two-decimal values
            assert abs(float(got) / value - 1) < 2e-4, key
            continue
        assert (float(got) if isinstance(got, (int, float)) else got) == value, key
    assert r['hetatm']['records'] == ref['hetatm']['records']
    assert r['hetatm']['raw_lines'] == ref['hetatm']['raw_lines']


@pytest.mark.parametrize("pid", IDS)
def test_chain_break_rule_only_removes_angles_across_breaks(pid, reference):
    loaded = load_structure(raw(f"{pid}.pdb.gz"), f"{pid}.pdb.gz")
    d = build_pdb_data(loaded)
    res = AngleAnalyzer().calculate_bond_angles(d)          # version 1 default
    kept = [[a['chain_id'], a['residue_center'], a['residue_name'], a['complementary_angle']] for a in res['bond_angles']]
    assert len(kept) + res['skipped_angles'] == len(reference[pid]['angles'])
    assert all(k in reference[pid]['angles'] for k in kept)
    if not res['chain_breaks']:
        assert kept == reference[pid]['angles']


@pytest.mark.parametrize("pid", ["1CRN", "1D3Z", "1J7W"])
def test_mmcif_gives_the_same_results_as_pdb(pid):
    a_loaded = load_structure(raw(f"{pid}.pdb.gz"), f"{pid}.pdb.gz")
    b_loaded = load_structure(raw(f"{pid}.cif.gz"), f"{pid}.cif.gz")
    assert b_loaded.fmt == 'mmcif' and a_loaded.fmt == 'pdb'
    da, a = run_all(a_loaded)
    db, b = run_all(b_loaded)
    assert da['model_count'] == db['model_count']
    assert da['total_atoms'] == db['total_atoms'] and da['total_residues'] == db['total_residues']
    assert [(c['chain_id'], c['sequence']) for c in da['chains']] == [(c['chain_id'], c['sequence']) for c in db['chains']]
    assert math.isclose(a['geometry']['radius_of_gyration'], b['geometry']['radius_of_gyration'], abs_tol=1e-6)
    assert math.isclose(a['geometry']['surface_area'], b['geometry']['surface_area'], abs_tol=1e-4)
    av = [x['complementary_angle'] for x in a['angles']['bond_angles']]
    bv = [x['complementary_angle'] for x in b['angles']['bond_angles']]
    assert len(av) == len(bv) and max(abs(p - q) for p, q in zip(av, bv)) < 1e-6
    ad = [x['distance_angstrom'] for x in a['distances']['all_distances']]
    bd = [x['distance_angstrom'] for x in b['distances']['all_distances']]
    assert len(ad) == len(bd) and max(abs(p - q) for p, q in zip(ad, bd)) < 1e-6
    assert a['phys']['molecular_weight'] == pytest.approx(b['phys']['molecular_weight'])
    assert a['phys']['isoelectric_point'] == pytest.approx(b['phys']['isoelectric_point'])
    assert a['hetatm']['count'] == b['hetatm']['count']
    key = lambda r: (r['chain_id'], int(r['residue_number']), r['residue_name'], r['atom_name'])
    for ra, rb in zip(sorted(a['hetatm']['records'], key=key), sorted(b['hetatm']['records'], key=key)):
        assert ra['residue_name'] == rb['residue_name'] and ra['atom_name'] == rb['atom_name']
        assert all(abs(float(ra[k]) - float(rb[k])) < 1e-3 for k in ('x_coord', 'y_coord', 'z_coord'))


def test_every_model_of_an_nmr_ensemble_can_be_analysed():
    loaded = load_structure(raw("1D3Z.cif.gz"), "1D3Z.cif.gz")
    assert loaded.model_count == 10
    rgs = []
    for m in range(loaded.model_count):
        d, r = run_all(loaded, m)
        assert d['model_index'] == m and len(r['angles']['bond_angles']) == 74
        rgs.append(r['geometry']['radius_of_gyration'])
    assert len(set(round(x, 6) for x in rgs)) > 1        # models really differ


def test_synthetic_gap_is_detected_and_angles_across_it_are_skipped():
    text = gzip.decompress(raw("1CRN.pdb.gz")).decode()
    gapped = '\n'.join(l for l in text.split('\n') if not (l.startswith('ATOM') and l[22:26].strip() == '20'))
    loaded = load_structure(gapped.encode(), "1CRN_gap.pdb")
    d = build_pdb_data(loaded)
    res = AngleAnalyzer().calculate_bond_angles(d)
    assert [(b['after_residue'], b['before_residue']) for b in res['chain_breaks']] == [('19', '21')]
    assert res['skipped_angles'] == 2
    assert '19' not in [a['residue_center'] for a in res['bond_angles']]
    assert '21' not in [a['residue_center'] for a in res['bond_angles']]
    legacy = AngleAnalyzer().calculate_bond_angles(d, skip_chain_breaks=False)
    assert len(legacy['bond_angles']) == len(res['bond_angles']) + 2


def test_atom_sets_select_the_intended_atoms():
    loaded = load_structure(raw("1J7W.pdb.gz"), "1J7W.pdb.gz")
    d = build_pdb_data(loaded)
    n_all = len(select_atoms(d, 'all'))
    n_nowater = len(select_atoms(d, 'no_water'))
    n_protein = len(select_atoms(d, 'protein'))
    n_ca = len(select_atoms(d, 'ca'))
    assert n_all == d['total_atoms'] and n_ca == d['ca_atoms']
    assert n_all > n_nowater > n_protein > n_ca
    g = StructuralAnalyzer().analyze_geometry(d, 'protein')
    assert g['atom_count'] == n_protein and g['atom_set'] == 'protein'


def test_chain_export_from_mmcif_reloads_with_the_same_atoms():
    loaded = load_structure(raw("1J7W.cif.gz"), "1J7W.cif.gz")
    d = build_pdb_data(loaded)
    chain = d['chains'][0]
    content, ext = chain_pdb(loaded, d, chain)
    again = build_pdb_data(load_structure(content.encode(), f"chain.{ext}"))
    n = sum(1 for a in d['coordinates']['atoms'] if a['chain_id'] == chain['chain_id'] and a['is_standard_residue'])
    assert again['total_atoms'] == n
    assert again['chains'][0]['sequence'] == chain['sequence']


def test_format_detection():
    assert detect_format("data_1ABC\n#\nloop_\n_atom_site.group_PDB", "x") == 'mmcif'
    assert detect_format("HEADER    PROTEIN", "x.pdb") == 'pdb'
    assert detect_format("", "abc.cif.gz") == 'mmcif'


@pytest.mark.skipif(os.environ.get("PROFA_NETWORK") != "1", reason="set PROFA_NETWORK=1 to test downloads")
def test_fetch_from_rcsb_and_alphafold():
    from profa.io.fetch import fetch_by_id
    data, name, source = fetch_by_id("1CRN")
    assert source == 'rcsb' and load_structure(data, name).fmt == 'mmcif'
    data, name, source = fetch_by_id("P69905")
    assert source == 'alphafold' and build_pdb_data(load_structure(data, name, source))['chains']


def test_ca_only_models_use_the_ca_distance_fallback():
    text = gzip.decompress(raw("1CRN.pdb.gz")).decode()
    ca_only = '\n'.join(l for l in text.split('\n')
                        if not l.startswith('ATOM') or (l[12:16].strip() == 'CA' and l[22:26].strip() != '30'))
    d = build_pdb_data(load_structure(ca_only.encode(), "1CRN_ca.pdb"))
    res = AngleAnalyzer().calculate_bond_angles(d)
    assert [(b['after_residue'], b['before_residue'], b['c_n_distance']) for b in res['chain_breaks']] == [('29', '31', None)]
    assert res['skipped_angles'] == 2
