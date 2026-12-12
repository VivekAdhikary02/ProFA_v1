"""Phases 3 and 4: MolViewSpec scenes for the 3D viewer, reports and exports."""

import io
import json
import zipfile

import pytest

from conftest import DATA
from profa.analysis.angles import AngleAnalyzer
from profa.analysis.pipeline import structure_analyses
from profa.analysis.sequence import SequenceAnalyzer
from profa.core.structure_data import build_pdb_data
from profa.io.loader import load_structure
from profa.report import builder
from profa.report.export import build_zip
from profa.report.tables import all_tables, summary
from profa.ui import scene as sc


def full(pid, ext='pdb'):
    l = load_structure((DATA / f'{pid}.{ext}.gz').read_bytes(), f'{pid}.{ext}.gz')
    d = build_pdb_data(l)
    r = structure_analyses(l, d)
    r['bond_angles'] = AngleAnalyzer().calculate_bond_angles(d)
    seqs = SequenceAnalyzer().extract_sequences(d)
    r['sequences'] = {'sequences': seqs}
    r['physicochemical'] = SequenceAnalyzer().analyze_physicochemical([x['sequence'] for x in seqs])
    r['basic_info'] = {'structure_id': d['structure_id'], 'experimental_method': d['experimental_method'],
                       'resolution': d.get('resolution'), 'total_chains': len(d['chains']), 'total_residues': d['total_residues'],
                       'total_atoms': d['total_atoms'], 'model_count': l.model_count, 'model_index': 0, 'chain_details': d['chains']}
    return l, r


@pytest.fixture(scope='module')
def hsg():
    return full('1HSG')


def residues(r):
    return [{'chain_id': x['chain_id'], 'residue_id': x['residue_id'], 'residue_name': x['residue_name']}
            for x in r['secondary']['residues']]


def walk(node):
    yield node
    for c in node.get('children', []):
        yield from walk(c)


def test_every_scheme_and_representation_builds(hsg):
    l, r = hsg
    for scheme in sc.COLOUR_SCHEMES:
        for rep in sc.REPRESENTATIONS:
            doc, legend = sc.build_scene(l.fmt, 0, residues(r), r, representation=rep, scheme=scheme, label_smallest=3)
            json.dumps(doc)
            assert doc['metadata']['version'].startswith('1') and legend
            kinds = [n['kind'] for n in walk(doc['root'])]
            assert kinds.count('download') == 1 and 'representation' in kinds


def test_angle_arcs_are_the_smallest_kappa(hsg):
    l, r = hsg
    doc, _ = sc.build_scene(l.fmt, 0, residues(r), r, label_smallest=5)
    prims = [n['params'] for n in walk(doc['root']) if n['kind'] == 'primitive']
    assert len(prims) == 5
    smallest = sorted(r['ca_geometry']['rows'], key=lambda x: x['kappa'])[:5]
    for p, row in zip(prims, smallest):
        assert p['kind'] == 'angle_measurement'
        assert p['b'] == sc.selector(row['chain_id'], row['residue_id'], 'CA')
        assert p['a'] == sc.selector(row['chain_id'], row['previous'], 'CA')
        assert f"{row['kappa']:.1f}" in p['label_template']


def test_colour_groups_cover_residues_once(hsg):
    l, r = hsg
    res = residues(r)
    for scheme in ('chain', 'secondary', 'residue_class', 'ramachandran', 'kappa_percentile'):
        groups, _, _ = sc.colour_groups(scheme, res, r)
        members = [m for v in groups.values() for m in v]
        assert len(members) == len(set(members)), scheme


def test_selector_insertion_codes():
    assert sc.selector('A', '52A') == {'auth_asym_id': 'A', 'auth_seq_id': 52, 'pdbx_PDB_ins_code': 'A'}
    assert sc.selector('B', '-3', 'CA') == {'auth_asym_id': 'B', 'auth_seq_id': -3, 'auth_atom_id': 'CA'}


def test_viewer_component_files_present():
    from pathlib import Path
    d = Path(sc.__file__).parent / 'components' / 'molviewer'
    for f in ('index.html', 'molstar.js', 'molstar.css', 'molstar-dark.css', 'LICENSE_MOLSTAR.txt'):
        assert (d / f).exists(), f
    assert 'profa://structure' in (d / 'index.html').read_text()


def test_tables_summary_and_reports(hsg):
    l, r = hsg
    t = all_tables(r)
    for name in ('bond_angles', 'ca_virtual_geometry', 'ramachandran', 'hydrogen_bonds', 'ligands', 'pockets', 'sasa'):
        assert name in t and len(t[name])
    s = summary(r)
    assert s['structure_id'] == '1HSG' and s['ligands'] >= 1
    assert not hasattr(builder, 'build_html') and not hasattr(builder, 'methods_text')   # PDF only, no Methods paragraph
    pdf = builder.build_pdf(r, list(builder.SECTIONS))
    assert pdf[:4] == b'%PDF' and len(pdf) > 50_000
    z = zipfile.ZipFile(io.BytesIO(build_zip(r, '1HSG', pdf)))
    names = z.namelist()
    assert 'summary.json' in names and 'tables/ca_virtual_geometry.csv' in names and '1HSG_all_tables.xlsx' in names
    assert '1HSG_report.pdf' in names


def test_predicted_model_report():
    l, r = full('AF-P69905-F1-model_v6', 'cif')
    assert summary(r)['predicted']
    assert any('pLDDT' in h for h in builder.highlights(r))
    pdf = builder.build_pdf(r, ['summary', 'quality'])
    assert pdf[:4] == b'%PDF'
