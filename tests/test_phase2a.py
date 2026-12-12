"""
Phase 2a: secondary structure, C-alpha virtual geometry, Ramachandran, SASA and contacts.

External reference values (tests/reference/external_tools.json.gz) were produced once
with mkdssp 4.6.1, MolProbity's ramalyze (cctbx-base 2026.11), FreeSASA and MDTraj.
"""

import gzip
import json
from pathlib import Path

import numpy as np
import pytest

from conftest import IDS, DATA
from profa.analysis import ca_geometry, contacts, ramachandran, secondary, surface
from profa.analysis.angles import AngleAnalyzer
from profa.analysis.pipeline import structure_analyses
from profa.core.structure_data import build_pdb_data
from profa.io.loader import load_structure

EXT = json.loads(gzip.decompress((Path(__file__).parent / 'reference' / 'external_tools.json.gz').read_bytes()))
STRUCTURES = list(EXT['structures'])


def raw(pid, fmt):
    return (DATA / f'{pid}.{fmt}.gz').read_bytes()


def load(pid):
    loaded = load_structure(raw(pid, 'pdb'), f'{pid}.pdb.gz')
    return loaded, build_pdb_data(loaded)


@pytest.fixture(scope='module')
def data():
    return {pid: load(pid) for pid in STRUCTURES}


def test_dssp_matches_mkdssp(data):
    total = agree = 0
    for pid in STRUCTURES:
        ref = EXT['structures'][pid]['dssp']
        for r in secondary.assign_secondary_structure(data[pid][1])['residues']:
            key = f"{r['chain_id']}|{r['residue_id']}"
            if key in ref:
                total += 1
                agree += r['dssp'] == ref[key].replace('P', '-')
    assert total > 1900
    assert agree / total >= 0.999


def test_ramachandran_matches_molprobity(data):
    for pid in STRUCTURES:
        ref = EXT['structures'][pid]['rama']
        rows = {f"{r['chain_id']}|{r['residue_id']}": r for r in ramachandran.ramachandran(data[pid][1])['rows']}
        common = set(ref) & set(rows)
        assert len(common) == len(ref)
        for key in common:
            cls, verdict, score = ref[key]
            assert rows[key]['rama_class'] == cls, (pid, key)
            assert rows[key]['evaluation'] == verdict, (pid, key)
            assert abs(100 * rows[key]['contour'] - score) < 0.01, (pid, key)


def test_contact_map_matches_mdtraj(data):
    for pid in STRUCTURES:
        cm = contacts.contact_map(data[pid][1])
        keys = cm['residues']
        i, j = np.nonzero(np.triu(cm['matrix']))
        mine = sorted(f"{keys[a]['chain_id']}|{keys[a]['residue_id']}|{keys[b]['chain_id']}|{keys[b]['residue_id']}"
                      for a, b in zip(i, j))
        assert mine == EXT['structures'][pid]['contacts_4.5'], pid


def test_sasa_close_to_freesasa(data):
    for pid in STRUCTURES:
        s = surface.sasa(data[pid][0])
        assert abs(s['total'] / EXT['structures'][pid]['freesasa_total'] - 1) < 0.03, pid


def test_kappa_equals_bond_angle(data):
    """kappa is the same quantity as ProFA's C-alpha virtual bond angle."""
    for pid in STRUCTURES:
        d = data[pid][1]
        bond = {(a['chain_id'], str(a['residue_center'])): a['complementary_angle']
                for a in AngleAnalyzer().calculate_bond_angles(d)['all_angles']}
        rows = ca_geometry.kappa_tau(d)
        assert len(rows) == len(bond)
        for r in rows:
            assert abs(r['kappa'] - bond[(r['chain_id'], r['residue_id'])]) < 1e-9


def test_reference_sane():
    ref = ca_geometry.load_reference()
    q = ref['kappa_quantiles']
    assert ref['provenance']['chains_used'] > 1000
    assert 89 < q['ALL|H']['q'][500] < 94          # alpha helix ~91 degrees
    assert 118 < q['ALL|E']['q'][500] < 128        # strand ~120-125 degrees


def test_flags_rare(data):
    for pid in STRUCTURES:
        d = data[pid][1]
        ss = {(r['chain_id'], r['residue_id']): r['ss3'] for r in secondary.assign_secondary_structure(d)['residues']}
        a = ca_geometry.annotate(d, ss)
        assert len(a['flagged']) / len(a['rows']) < 0.05, pid


def test_tau_helix_value(data):
    """Ideal alpha helices have a C-alpha virtual torsion near +50 degrees."""
    d = data['2LZM'][1]
    ss = {(r['chain_id'], r['residue_id']): r['ss3'] for r in secondary.assign_secondary_structure(d)['residues']}
    taus = [r['tau'] for r in ca_geometry.annotate(d, ss)['rows'] if r['ss3'] == 'H' and r['tau'] is not None]
    assert 45 < np.median(taus) < 55


def test_pipeline_runs_on_all_inputs():
    for pid in IDS:
        for fmt in ('pdb', 'cif'):
            try:
                data_bytes = raw(pid, fmt)
            except FileNotFoundError:
                continue
            loaded = load_structure(data_bytes, f'{pid}.{fmt}.gz')
            out = structure_analyses(loaded, build_pdb_data(loaded))
            assert out['ramachandran']['n'] > 0 and 'error' not in out['surface']


def test_mmcif_equals_pdb():
    for pid in ('1CRN', '1D3Z', '1J7W'):
        a = load_structure(raw(pid, 'pdb'), f'{pid}.pdb.gz')
        b = load_structure(raw(pid, 'cif'), f'{pid}.cif.gz')
        ra = structure_analyses(a, build_pdb_data(a))
        rb = structure_analyses(b, build_pdb_data(b))
        assert [r['dssp'] for r in ra['secondary']['residues']] == [r['dssp'] for r in rb['secondary']['residues']]
        assert ra['ramachandran']['counts'] == rb['ramachandran']['counts']
        assert abs(ra['surface']['total'] - rb['surface']['total']) < 1.0


def test_chain_break_respected():
    """Removing residue 20 of crambin removes kappa at 19 and 21 and tau spanning the gap."""
    text = gzip.decompress(raw('1CRN', 'pdb')).decode()
    lines = [l for l in text.splitlines() if not (l.startswith('ATOM') and l[22:26].strip() == '20')]
    loaded = load_structure('\n'.join(lines).encode(), 'gap.pdb')
    rows = {r['residue_id']: r for r in ca_geometry.kappa_tau(build_pdb_data(loaded))}
    assert '19' not in rows and '21' not in rows and '20' not in rows
    assert rows['18']['tau'] is None
    rama = {r['residue_id'] for r in ramachandran.ramachandran(build_pdb_data(loaded))['rows']}
    assert '19' not in rama and '21' not in rama
