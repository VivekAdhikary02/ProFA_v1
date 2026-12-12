"""
Reference values from independent tools for the version 1 accuracy audit (run in the validation environment,
not needed to run ProFA): FreeSASA totals with ProtOr radii (Shrake-Rupley, 200 points, and Lee-Richards),
MDTraj C-alpha angles and radius of gyration, Biopython ProtParam values for every analysed chain sequence, and
a selenomethionine copy of 2LZM (every Met turned into an MSE HETATM residue) for the modified-residue tests.
Writes tests/reference/external_v1audit.json.gz and tests/data/2LZM_MSE.pdb.gz.

    python tools/validation/make_external_v1audit.py
"""

import gzip
import json
import sys
from pathlib import Path

import freesasa
import gemmi
import mdtraj as md
import numpy as np
from Bio.SeqUtils.IsoelectricPoint import IsoelectricPoint
from Bio.SeqUtils.ProtParam import ProteinAnalysis

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from profa.io.loader import load_structure                       # noqa: E402
from profa.core.structure_data import build_pdb_data              # noqa: E402
from profa.analysis import ca_geometry                            # noqa: E402
from profa.analysis.sequence import SequenceAnalyzer              # noqa: E402

DATA = ROOT / 'tests' / 'data'
IDS = ['1CRN', '1UBQ', '1HSG', '4HHB', '1J7W', '4AKE', '2LZM', '1D3Z']
freesasa.setVerbosity(freesasa.silent)
TMP = Path('/tmp/profa_audit'); TMP.mkdir(exist_ok=True)


def first_model(pid):
    f = DATA / f'{pid}.pdb.gz'
    st = gemmi.read_structure(str(f)); st.remove_hydrogens()
    while len(st) > 1:
        del st[1]
    out = TMP / f'{pid}.pdb'; st.write_pdb(str(out))
    return f, out


def mse_copy():
    """2LZM with every MET written as an MSE HETATM residue (SD -> SE), as in a selenomethionine crystal."""
    lines = []
    for line in gzip.decompress((DATA / '2LZM.pdb.gz').read_bytes()).decode().splitlines():
        if line.startswith('ATOM') and line[17:20] == 'MET':
            line = 'HETATM' + line[6:17] + 'MSE' + line[20:]
            if line[12:16] == ' SD ':
                line = line[:12] + 'SE  ' + line[16:76] + 'SE' + line[78:]
        elif line.startswith('SEQRES'):
            line = line.replace('MET', 'MSE')
        lines.append(line)
    (DATA / '2LZM_MSE.pdb.gz').write_bytes(gzip.compress(('\n'.join(lines) + '\n').encode()))


ref = {'sasa': {}, 'kappa': {}, 'rg_ca': {}, 'protparam': {}}
for pid in IDS:
    f, pdb = first_model(pid)
    l = load_structure(f.read_bytes(), f.name); d = build_pdb_data(l)
    s = freesasa.Structure(str(pdb), options={'hetatm': False, 'skip-unknown': True})
    ref['sasa'][pid] = {
        'sr200': freesasa.calc(s, freesasa.Parameters({'algorithm': freesasa.ShrakeRupley, 'n-points': 200})).totalArea(),
        'lr': freesasa.calc(s, freesasa.Parameters({'algorithm': freesasa.LeeRichards, 'n-slices': 100})).totalArea()}
    t = md.load(str(pdb))
    idx = {(a.residue.chain.chain_id, str(a.residue.resSeq)): a.index for a in t.topology.atoms if a.name == 'CA'}
    trip, keys = [], []
    for r in ca_geometry.kappa_tau(d):
        k = [(r['chain_id'], str(x)) for x in (r['previous'], r['residue_id'], r['next'])]
        if all(x in idx for x in k):
            trip.append([idx[x] for x in k]); keys.append(f"{r['chain_id']}:{r['residue_id']}")
    ang = np.degrees(md.compute_angles(t, np.array(trip))[0]).tolist()
    ref['kappa'][pid] = dict(zip(keys, ang))
    ca = [a.index for a in t.topology.atoms if a.name == 'CA' and a.residue.is_protein]
    ref['rg_ca'][pid] = float(md.compute_rg(t.atom_slice(ca))[0]) * 10
    for sq in SequenceAnalyzer().extract_sequences(d, l):
        seq = sq['analysed']
        if 'X' in seq:
            continue
        pa = ProteinAnalysis(seq)
        ref['protparam'][f"{pid}:{sq['chain_id']}"] = {
            'sequence': seq, 'mw': pa.molecular_weight(), 'pi': IsoelectricPoint(seq).pi(), 'gravy': pa.gravy(),
            'instability': pa.instability_index(), 'aromaticity': pa.aromaticity(),
            'extinction': list(pa.molar_extinction_coefficient())}
mse_copy()
(ROOT / 'tests' / 'reference' / 'external_v1audit.json.gz').write_bytes(gzip.compress(json.dumps(ref).encode()))
print({k: len(v) for k, v in ref.items()})
