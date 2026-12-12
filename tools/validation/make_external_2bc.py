"""Builds tests/reference/external_tools_2bc.json.gz with outputs of independent programs.
Needs gemmi, mdtraj, pdb2pqr, prody, cctbx-base (mmtbx), freesasa and US-align; not needed to run ProFA."""
import contextlib, gzip, io, json, logging, os, subprocess, sys, tempfile
from pathlib import Path
import numpy as np, gemmi, mdtraj as md, freesasa, prody, iotbx.pdb
from mmtbx.validation.cbetadev import cbetadev
from pdb2pqr.main import build_main_parser, main_driver
ROOT = Path(__file__).resolve().parents[2]; sys.path.insert(0, str(ROOT))
from profa.io.loader import load_structure
from profa.core.structure_data import build_pdb_data
from profa.analysis import interactions as I, interfaces as F

DATA = ROOT / 'tests' / 'data'; TD = tempfile.mkdtemp()
logging.disable(logging.WARNING); prody.confProDy(verbosity='none'); freesasa.setVerbosity(freesasa.silent)
PAR = freesasa.Parameters({'algorithm': freesasa.ShrakeRupley, 'n-slices': 100})
HIS = {"HIS", "HID", "HIE", "HIP", "HSD", "HSE"}
SYM = {'OD2': 'OD1', 'OE2': 'OE1', 'NH2': 'NH1'}

def L(pid, ext='pdb'):
    l = load_structure((DATA / f'{pid}.{ext}.gz').read_bytes(), f'{pid}.{ext}.gz'); return l, build_pdb_data(l)

def protonate(pid):
    p = os.path.join(TD, f'{pid}.pdb'); out = []
    for line in gzip.decompress((DATA / f'{pid}.pdb.gz').read_bytes()).decode().splitlines():
        if line.startswith('ENDMDL'): break
        if line.startswith(('ATOM', 'TER', 'CRYST1')): out.append(line)
    open(p, 'w', encoding='utf-8').write('\n'.join(out) + '\nEND\n')
    h = os.path.join(TD, f'{pid}_H.pdb')
    main_driver(build_main_parser().parse_args(['--ff=AMBER', '--keep-chain', '--pdb-output', h, p, os.path.join(TD, f'{pid}.pqr')]))
    return h

def subset(pid, ext, chains, model=0):
    s = gemmi.read_structure(str(DATA / f'{pid}.{ext}.gz')); s.remove_ligands_and_waters(); s.remove_hydrogens()
    while len(s) > model + 1: del s[len(s) - 1]
    while len(s) > 1: del s[0]
    for c in [c.name for c in s[0]]:
        if c not in chains: s[0].remove_chain(c)
    p = os.path.join(TD, f"{pid}_{''.join(chains)}.pdb"); s.write_pdb(p); return p

def area(pid, chains):
    return freesasa.calc(freesasa.Structure(subset(pid, 'pdb', chains), options={'hetatm': False, 'skip-unknown': True}), PAR).totalArea()

ref = {'tools': {'usalign': '20241201', 'prody': prody.__version__, 'pdb2pqr': '3.8.0', 'mdtraj': md.__version__,
                 'cctbx-base': '2026.11', 'gemmi': gemmi.__version__}}
ref['disulfides'] = {pid: sorted(sorted([f"{c.partner1.chain_name}|{c.partner1.res_id.seqid.num}",
                                         f"{c.partner2.chain_name}|{c.partner2.res_id.seqid.num}"])
                                 for c in gemmi.read_structure(str(DATA / f'{pid}.cif.gz')).connections
                                 if c.type == gemmi.ConnectionType.Disulf) for pid in ['1CRN', '1HEL', '1BRS']}
fixed_sc = {k[1] for k in I.FIXED_H}
ref['hbonds_fixed'] = {}
for pid in ['2LZM', '1BRS']:
    t = md.load_pdb(protonate(pid)); top = t.topology; key = lambda a: f"{a.residue.chain.chain_id}|{a.residue.resSeq}"
    S = set()
    for d_, h_, a_ in md.baker_hubbard(t, freq=0.0, periodic=False):
        D, A = top.atom(d_), top.atom(a_)
        if (D.name == 'N' and A.name in ('O', 'OXT')) or key(D) == key(A) or A.element.symbol not in 'NO': continue
        if D.residue.name in HIS and D.name in ('ND1', 'NE2'): continue
        if D.name == 'N' or D.name in fixed_sc:
            S.add('|'.join([key(D), D.name, key(A), SYM.get(A.name, A.name)]))
    ref['hbonds_fixed'][pid] = sorted(S)
ref['cbeta'] = {}
for pid in ['2LZM', '1HEL', '1BRS']:
    h = iotbx.pdb.input(source_info=None, lines=gzip.decompress((DATA / f'{pid}.pdb.gz').read_bytes()).decode()).construct_hierarchy()
    for mm in list(h.models())[1:]: h.remove_model(mm)
    with contextlib.redirect_stdout(io.StringIO()):
        cb = cbetadev(pdb_hierarchy=h, outliers_only=False, out=io.StringIO(), quiet=True)
    ref['cbeta'][pid] = {f"{r.chain_id.strip()}|{r.resseq.strip() + r.icode.strip()}": r.deviation
                         for r in cb.results if r.altloc.strip() in ('', 'A')}
ref['gnm'] = {}
for pid in ['1UBQ', '2LZM']:
    st = prody.parsePDB(str(DATA / f'{pid}.pdb.gz'), model=1); c = st.select('protein and name CA and not altloc B C')
    G = prody.GNM(); G.buildKirchhoff(c, cutoff=7.3); G.calcModes(n_modes=None); ref['gnm'][pid] = prody.calcSqFlucts(G).tolist()
    A = prody.ANM(); A.buildHessian(c, cutoff=15.0); A.calcModes(n_modes=10); ref['gnm'][pid + '_anm'] = A.getEigvals().tolist()
ref['usalign'] = {}
for a, ea, ca, b, eb, cb_ in [('1AKE', 'pdb', 'A', '4AKE', 'pdb', 'A'), ('4HHB', 'pdb', 'A', '4HHB', 'pdb', 'B'),
                              ('AF-P69905-F1-model_v6', 'cif', 'A', '4HHB', 'pdb', 'A')]:
    out = subprocess.run(['USalign', subset(a, ea, [ca]), subset(b, eb, [cb_]), '-TMscore', '5', '-outfmt', '2'],
                         capture_output=True, text=True).stdout
    row = [x for x in out.splitlines() if not x.startswith('#')][0].split('\t')
    ref['usalign'][f'{a}:{ca}|{b}:{cb_}'] = {'tm1': float(row[2]), 'tm2': float(row[3]), 'rmsd': float(row[4]), 'aligned': int(row[10])}
p = os.path.join(TD, '1d3z.pdb'); open(p, 'wb').write(gzip.decompress((DATA / '1D3Z.pdb.gz').read_bytes()))
f = md.load_pdb(p); f = f.atom_slice(f.topology.select('name CA and protein')); f.superpose(f, 0)
x = f.xyz * 10; ref['rmsf_1D3Z_first'] = np.sqrt(((x - x.mean(0)) ** 2).sum(2).mean(0)).tolist()
ref['bsa'] = {}
for pid in ['1BRS', '4HHB']:
    l, d = L(pid)
    for it in F.interfaces(l, d):
        a, b = it['chain_a'], it['chain_b']; ref['bsa'][f'{pid}|{a}|{b}'] = area(pid, [a]) + area(pid, [b]) - area(pid, [a, b])
(ROOT / 'tests' / 'reference' / 'external_tools_2bc.json.gz').write_bytes(gzip.compress(json.dumps(ref).encode()))
print({k: len(v) for k, v in ref.items()})
