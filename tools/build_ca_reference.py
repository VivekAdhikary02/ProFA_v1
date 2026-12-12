"""
Build profa/data/ca_reference.json.gz: C-alpha virtual angle (kappa) and torsion
(tau) reference distributions from chains of the MolProbity Top8000 set.

Run:  python tools/build_ca_reference.py <cache-dir-with-cif.gz-files> <chain-list.csv> [max_chains]
The chain list is Top8000-best_hom50_pdb_chain_list.csv from
https://github.com/rlabduke/reference_data (CC BY 4.0, Richardson Lab, Duke University).
"""
import csv, gzip, json, sys, random
from collections import defaultdict
from datetime import date
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from profa.analysis.ca_geometry import kappa_tau                  # noqa: E402
from profa.analysis.secondary import assign_secondary_structure   # noqa: E402
from profa.core.structure_data import build_pdb_data              # noqa: E402
from profa.io.loader import load_structure                        # noqa: E402

MAX_B, KAPPA_MIN, KAPPA_STEP, KAPPA_BINS, TAU_MIN, TAU_STEP, TAU_BINS = 30.0, 40.0, 1.0, 140, -180.0, 5.0, 72


def chain_rows(path: Path, chain: str):
    loaded = load_structure(path.read_bytes(), path.name)
    d = build_pdb_data(loaded, 0)
    d['chains'] = [c for c in d['chains'] if c['chain_id'] == chain]
    ss = {(r['chain_id'], r['residue_id']): r['ss3'] for r in assign_secondary_structure(d)['residues']}
    rows = []
    for r in kappa_tau(d):
        if r['max_bfactor'] < MAX_B and r['min_occupancy'] >= 1.0:
            r['ss3'] = ss.get((r['chain_id'], r['residue_id']))
            rows.append(r)
    return rows


def main(cache, chain_list, max_chains=None):
    chains = [(r['pdb_id'].upper(), r['chain']) for r in csv.DictReader(open(chain_list, encoding='utf-8'))]
    random.Random(2026).shuffle(chains)
    if max_chains:
        chains = chains[:int(max_chains)]
    kappa = defaultdict(list)
    kt = defaultdict(list)
    used = []
    for pid, ch in chains:
        f = Path(cache) / f"{pid}.cif.gz"
        if not f.exists():
            continue
        try:
            rows = chain_rows(f, ch)
        except Exception as exc:
            print('skip', pid, ch, exc)
            continue
        if not rows:
            continue
        used.append(f"{pid}_{ch}")
        for r in rows:
            for key in ('ALL', r['residue_name'], f"ALL|{r['ss3']}", f"{r['residue_name']}|{r['ss3']}"):
                kappa[key].append(r['kappa'])
            if r['tau'] is not None:
                kt['ALL'].append((r['kappa'], r['tau']))
                kt['GLY' if r['residue_name'] == 'GLY' else 'NONGLY'].append((r['kappa'], r['tau']))
    quant = {k: {'n': len(v), 'q': [round(float(x), 3) for x in np.quantile(v, np.linspace(0, 1, 1001))]}
             for k, v in kappa.items() if len(v) >= 50}
    pct = {}
    for key, pts in kt.items():
        a = np.array(pts)
        h, _, _ = np.histogram2d(a[:, 0], a[:, 1], bins=[KAPPA_BINS, TAU_BINS],
                                 range=[[KAPPA_MIN, KAPPA_MIN + KAPPA_BINS * KAPPA_STEP], [TAU_MIN, TAU_MIN + TAU_BINS * TAU_STEP]])
        # light Gaussian smoothing (1 bin; wraps in tau) so sparse cells are not called rare by chance
        from scipy.ndimage import gaussian_filter
        h = gaussian_filter(h, sigma=1.0, mode=('nearest', 'wrap'))
        flat = h.ravel()
        order = np.argsort(flat)
        cum = np.cumsum(flat[order]) / flat.sum() * 100.0      # % of residues in cells at or below this density
        out = np.empty_like(flat)
        out[order] = cum
        pct[key] = np.round(out.reshape(h.shape), 3).tolist()
    ref = {
        'provenance': {
            'source': 'MolProbity Top8000-best_hom50 chain list (Williams et al. 2018), CC BY 4.0, Richardson Lab, Duke University',
            'chains_used': len(used), 'residues': quant['ALL']['n'],
            'filters': f'first model; chain from the list; three C-alpha atoms with B < {MAX_B:g} and occupancy 1; no chain breaks',
            'secondary_structure': 'ProFA DSSP (three states)',
            'kappa_tau_maps': 'glycine and non-glycine residues separately, Gaussian smoothing of 1 bin (1 degree kappa, 5 degrees tau)', 'built': str(date.today()), 'chains': used,
        },
        'kappa_quantiles': quant,
        'kappa_tau': {'kappa_min': KAPPA_MIN, 'kappa_step': KAPPA_STEP, 'kappa_bins': KAPPA_BINS,
                      'tau_min': TAU_MIN, 'tau_step': TAU_STEP, 'tau_bins': TAU_BINS, 'pct': pct},
    }
    out = Path(__file__).resolve().parents[1] / 'profa' / 'data' / 'ca_reference.json.gz'
    out.write_bytes(gzip.compress(json.dumps(ref).encode()))
    print('chains', len(used), 'residues', quant['ALL']['n'], 'written', out, out.stat().st_size)


if __name__ == '__main__':
    main(*sys.argv[1:])
