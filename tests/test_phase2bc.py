"""
Phases 2b and 2c. External reference values (tests/reference/external_tools_2bc.json.gz) come from
tools/validation/make_external_2bc.py: gemmi (deposited disulfides), PDB2PQR + MDTraj Baker-Hubbard
(hydrogen bonds), MolProbity cbetadev (cctbx), ProDy (GNM/ANM), US-align (TM-score), MDTraj (RMSF)
and FreeSASA (buried surface area).
"""

import gzip
import json
from pathlib import Path

import numpy as np
import pytest

from conftest import DATA
from profa.analysis import (batch, cbeta, compare, ensemble, flexibility, interactions, interfaces, ligands,
                            pockets, quality, sequence_extras, shape)
from profa.analysis.pipeline import structure_analyses
from profa.core.structure_data import build_pdb_data
from profa.io.loader import load_structure

EXT = json.loads(gzip.decompress((Path(__file__).parent / 'reference' / 'external_tools_2bc.json.gz').read_bytes()))
SYM = {'OD2': 'OD1', 'OE2': 'OE1', 'NH2': 'NH1'}


def L(pid, ext='pdb'):
    loaded = load_structure((DATA / f'{pid}.{ext}.gz').read_bytes(), f'{pid}.{ext}.gz')
    return loaded, build_pdb_data(loaded)


def test_disulfides_match_deposited_records():
    for pid, ref in EXT['disulfides'].items():
        mine = sorted(sorted([f"{x['residue_1']['chain_id']}|{x['residue_1']['residue_id']}",
                              f"{x['residue_2']['chain_id']}|{x['residue_2']['residue_id']}"])
                      for x in interactions.analyse(L(pid)[1])['disulfides'])
        assert mine == ref, pid


def test_fixed_hydrogen_bonds_agree_with_baker_hubbard():
    tot = common = mine_n = 0
    for pid, ref in EXT['hbonds_fixed'].items():
        mine = set()
        for h in interactions.analyse(L(pid)[1])['hydrogen_bonds']:
            if h['method'] != 'placed hydrogen' or (h['donor']['residue_name'] == 'HIS' and h['donor_atom'] != 'N'):
                continue
            mine.add('|'.join([h['donor']['chain_id'], h['donor']['residue_id'], h['donor_atom'],
                               h['acceptor']['chain_id'], h['acceptor']['residue_id'], SYM.get(h['acceptor_atom'], h['acceptor_atom'])]))
        ref = set(ref)
        tot += len(ref); mine_n += len(mine); common += len(ref & mine)
    assert common / tot > 0.9          # recall
    assert common / mine_n > 0.95      # precision


def test_salt_bridges_brute_force():
    _, d = L('4HHB')
    res = interactions._residues(d)
    expect = set()
    for a in res:
        for b in res:
            best = min([np.linalg.norm(p - q) for (n1, p) in a['atoms'].items() if (a['residue_name'], n1) in interactions.ANION
                        for (n2, q) in b['atoms'].items() if (b['residue_name'], n2) in interactions.CATION] or [99])
            if best <= interactions.SALT_MAX:
                expect.add(((a['chain_id'], a['residue_id']), (b['chain_id'], b['residue_id'])))
    got = {((x['anion']['chain_id'], x['anion']['residue_id']), (x['cation']['chain_id'], x['cation']['residue_id']))
           for x in interactions.salt_bridges(res)}
    assert got == expect and len(got) > 20


def test_cbeta_matches_molprobity():
    for pid, ref in EXT['cbeta'].items():
        mine = {f"{r['chain_id']}|{r['residue_id']}": r['deviation'] for r in cbeta.cbeta_deviations(L(pid)[1])['rows']}
        assert set(ref) <= set(mine)
        assert max(abs(mine[k] - v) for k, v in ref.items()) < 1e-3, pid


def test_gnm_anm_match_prody():
    for pid in ('1UBQ', '2LZM'):
        d = L(pid)[1]
        msf = np.array([r['msf'] for r in flexibility.gnm(d)['rows']])
        assert np.allclose(msf, EXT['gnm'][pid], rtol=1e-6)
        assert np.allclose(flexibility.anm(d)['eigenvalues'], EXT['gnm'][pid + '_anm'], rtol=1e-4)


def test_tm_score_matches_usalign():
    for key, ref in EXT['usalign'].items():
        (a, ca), (b, cb) = [x.split(':') for x in key.split('|')]
        ea = 'cif' if a.startswith('AF-') else 'pdb'
        r = compare.compare(L(a, ea)[1], L(b)[1], ca, cb)
        assert abs(r['tm_score_a'] - ref['tm1']) < 0.005, key
        assert abs(r['tm_score_b'] - ref['tm2']) < 0.005, key
        assert r['aligned'] == ref['aligned']


def test_rmsf_matches_mdtraj():
    rows = ensemble.ensemble(L('1D3Z')[0], reference='first')['rows']
    assert np.allclose([r['rmsf'] for r in rows], EXT['rmsf_1D3Z_first'], atol=1e-4)


def test_buried_surface_close_to_freesasa():
    for pid in ('1BRS', '4HHB'):
        l, d = L(pid)
        for it in interfaces.interfaces(l, d):
            ref = EXT['bsa'][f"{pid}|{it['chain_a']}|{it['chain_b']}"]
            tol = 0.025                                     # ProtOr radii as FreeSASA; residual from 100 vs 200 points
            assert abs(it['buried_surface_area'] / ref - 1) < tol, (pid, it['chain_a'], it['chain_b'])


def test_plddt_and_pae():
    l, d = L('AF-P69905-F1-model_v6', 'cif')
    q = quality.per_residue(d, quality.is_predicted(l))
    assert q['predicted'] and len(q['rows']) == 142 and q['mean_plddt'] > 90
    pae = quality.read_pae(gzip.decompress((DATA / 'AF-P69905-F1-predicted_aligned_error_v6.json.gz').read_bytes()))
    assert pae.shape == (142, 142)
    assert not quality.is_predicted(L('1UBQ')[0])


def test_shape_descriptors():
    s = shape.shape(L('1UBQ')[1])['whole']
    assert abs(s['rg'] - 11.4929) < 1e-3 and abs(s['anisotropy'] - 0.0779) < 1e-3     # MDTraj values
    assert 0.9 < s['rg_ratio'] < 1.1


def _ligand_overlap(pk, ligand_xyz, cutoff=2.0):
    """Fraction of ligand atoms within cutoff of each pocket's grid points."""
    from scipy.spatial import cKDTree
    return [float((cKDTree(p['points']).query(ligand_xyz)[0] <= cutoff).mean()) for p in pk['pockets']]


def test_ligand_site_and_pocket_find_drug():
    l, d = L('1HSG')
    env = ligands.environment(l, d)
    mk1 = [e for e in env if e['residue_name'] == 'MK1'][0]
    names = {r['residue_name'] + r['residue_id'] for r in mk1['residues']}
    assert {'ASP25', 'GLY27', 'ILE50'} <= names           # catalytic Asp and flap
    assert mk1['buried_fraction'] > 0.8
    pk = pockets.find_pockets(d)
    g = [x for x in ligands.ligand_groups(d) if x['residue_name'] == 'MK1'][0]
    ov = _ligand_overlap(pk, np.array([a['coordinates'] for a in g['atoms']]))
    assert ov[0] > 0.8                                    # the top pocket holds the drug


def test_sequence_extras_definitions():
    assert abs(sequence_extras.aliphatic_index('AVIL') - (25 + 2.9 * 25 + 3.9 * 50)) < 1e-9
    p = sequence_extras.chain_properties('MKWVTFISLLLLFSSAYS')
    assert p['extinction_reduced'] == 5500 + 1490
    curve = sequence_extras.charge_curve(['ACDK'], [2.0, 12.0])
    assert curve['charge'][0] > 0 > curve['charge'][1]


def test_pipeline_and_batch_all_structures():
    for f in sorted(DATA.glob('*.gz')):
        if 'predicted_aligned_error' in f.name:
            continue
        loaded = load_structure(f.read_bytes(), f.name)
        out = structure_analyses(loaded, build_pdb_data(loaded))
        errors = [k for k, v in out.items() if isinstance(v, dict) and 'error' in v and k not in ('anm', 'gnm')]
        assert not errors, (f.name, errors)
        row = batch.summarise(loaded, f.name)
        assert row['Residues'] > 0
