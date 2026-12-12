"""Final version 1 checks: residues with insertion codes keep chain order, and 3-10 helices extend like DSSP's."""
import gzip
from pathlib import Path

from profa.analysis import secondary
from profa.analysis.ca_geometry import ca_trace, kappa_tau
from profa.core.structure_data import build_pdb_data
from profa.io.loader import load_structure

DATA = Path(__file__).parent / 'data'


def _load(name):
    raw = (DATA / name).read_bytes()
    return build_pdb_data(load_structure(raw, name))


def test_insertion_codes_follow_chain_order():
    """2PTC (trypsin, chymotrypsinogen numbering): 184A comes before 184, and every Cα angle is measured."""
    d = _load('2PTC.cif.gz')
    ids = [r['residue_id'] for r in ca_trace(d)['E']]
    assert ids.index('184A') + 1 == ids.index('184') and ids.index('188A') + 1 == ids.index('188')
    assert ids.index('221A') + 1 == ids.index('221')
    rows = kappa_tau(d)
    assert sum(r['chain_id'] == 'E' for r in rows) == 221        # every residue of chain E with two bonded neighbours
    assert len(rows) == 277                                       # MDTraj on the same file: 277 angles


def test_three_ten_helices_extend_over_consecutive_turns():
    """mkdssp 4.6.1 on 2PTC: residues E:231-234 form one 3-10 helix (four residues, not three)."""
    d = _load('2PTC.cif.gz')
    ss = {r['residue_id']: r['dssp'] for r in secondary.assign_secondary_structure(d)['residues'] if r['chain_id'] == 'E'}
    assert ss['234'] == 'G'
