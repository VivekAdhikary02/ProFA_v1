"""All ProFA results as named tables (pandas DataFrames), shared by the ZIP export and the report."""

from __future__ import annotations

from typing import Any, Dict

import pandas as pd


def _res(t):
    return f"{t['chain_id']}:{t['residue_name']}{t['residue_id']}"


def _ok(x):
    return x is not None and not (isinstance(x, dict) and 'error' in x)


def summary(results: Dict[str, Any], loaded=None) -> Dict[str, Any]:
    """Key values of a run, used by the overview, the batch table and the report."""
    info = results.get('basic_info', {})
    ss = results.get('secondary', {}).get('fractions', {})
    rama = results.get('ramachandran', {})
    ca = results.get('ca_geometry', {})
    ang = results.get('bond_angles', {})
    smallest = (ang.get('smallest_angles') or [None])[0]
    sh = results.get('shape', {}).get('whole', {}) if _ok(results.get('shape')) else {}
    q = results.get('quality') if _ok(results.get('quality')) else {}
    inter = results.get('interactions', {}).get('summary', {}) if _ok(results.get('interactions')) else {}
    surf = results.get('surface') if _ok(results.get('surface')) else {}
    phys = results.get('physicochemical', {}).get('properties', {})
    return {
        'structure_id': info.get('structure_id'), 'method': info.get('experimental_method'), 'resolution': info.get('resolution'),
        'chains': info.get('total_chains'), 'residues': info.get('total_residues'), 'atoms': info.get('total_atoms'),
        'models': info.get('model_count'), 'model_analysed': (info.get('model_index') or 0) + 1,
        'helix': 100 * ss.get('H', 0), 'strand': 100 * ss.get('E', 0), 'coil': 100 * ss.get('C', 0),
        'rama_n': rama.get('n', 0), 'rama_favoured': rama.get('percent', {}).get('Favoured'),
        'rama_outliers': rama.get('counts', {}).get('Outlier'),
        'angles': len(ca.get('rows', [])), 'unusual_angles': len(ca.get('flagged', [])),
        'smallest_angle': smallest['complementary_angle'] if smallest else None,
        'smallest_at': f"{smallest['chain_id']}:{smallest['residue_name']}{smallest['residue_center']}" if smallest else None,
        'mean_angle': (ang.get('angle_statistics') or {}).get('mean_angle'),
        'chain_breaks': len(ang.get('chain_breaks', [])),
        'rg': sh.get('rg'), 'rg_ratio': sh.get('rg_ratio'),
        'sasa': surf.get('total') if surf else None,
        'predicted': bool(q.get('predicted')) if q else False,
        'mean_plddt': q.get('mean_plddt') if q else None, 'mean_ca_b': q.get('mean_ca_b') if q else None,
        'cbeta_outliers': len(results['cbeta']['outliers']) if _ok(results.get('cbeta')) else None,
        'hydrogen_bonds': inter.get('hydrogen_bonds'), 'salt_bridges': inter.get('salt_bridges'),
        'disulfides': inter.get('disulfides'),
        'molecular_weight': phys.get('molecular_weight'), 'pi': phys.get('isoelectric_point'),
        'ligands': len(results['ligands']) if isinstance(results.get('ligands'), list) else 0,
        'pockets': len(results['pockets'].get('pockets', [])) if _ok(results.get('pockets')) else 0,
        'interfaces': len(results['interfaces']) if isinstance(results.get('interfaces'), list) else 0,
    }


def all_tables(results: Dict[str, Any]) -> Dict[str, pd.DataFrame]:
    t: Dict[str, pd.DataFrame] = {}
    info = results.get('basic_info', {})
    if info.get('chain_details'):
        t['chains'] = pd.DataFrame([{k: c.get(k) for k in ('chain_id', 'chain_type', 'length', 'first_residue', 'last_residue', 'sequence')}
                                    for c in info['chain_details']])
    ang = results.get('bond_angles', {})
    if ang.get('all_angles'):
        t['bond_angles'] = pd.DataFrame([{'chain_id': a['chain_id'], 'residue_id': a['residue_center'], 'residue_name': a['residue_name'],
                                          'bond_angle_deg': a['complementary_angle'], 'raw_angle_deg': a['angle']} for a in ang['all_angles']])
        t['smallest_bond_angles'] = pd.DataFrame([{'rank': k, 'chain_id': a['chain_id'], 'residue_id': a['residue_center'],
                                                   'residue_name': a['residue_name'], 'bond_angle_deg': a['complementary_angle']}
                                                  for k, a in enumerate(ang.get('smallest_angles', [])[:10], start=1)])
    if ang.get('chain_breaks'):
        t['chain_breaks'] = pd.DataFrame(ang['chain_breaks'])
    ca = results.get('ca_geometry', {})
    if ca.get('rows'):
        t['ca_virtual_geometry'] = pd.DataFrame([{k: r.get(k) for k in ('chain_id', 'residue_id', 'residue_name', 'previous', 'next', 'kappa',
                                                                        'tau', 'ss3', 'reference_group', 'kappa_percentile',
                                                                        'kappa_tau_region', 'flag')} for r in ca['rows']])
    ss = results.get('secondary', {})
    if ss.get('residues'):
        t['secondary_structure'] = pd.DataFrame(ss['residues'])
    rama = results.get('ramachandran', {})
    if rama.get('rows'):
        t['ramachandran'] = pd.DataFrame([{k: r.get(k) for k in ('chain_id', 'residue_id', 'residue_name', 'phi', 'psi', 'omega',
                                                                 'rama_class', 'contour', 'evaluation')} for r in rama['rows']])
    surf = results.get('surface')
    if _ok(surf) and surf.get('rows'):
        t['sasa'] = pd.DataFrame(surf['rows'])
    con = results.get('contacts', {})
    if con.get('contact_order'):
        t['contact_order'] = pd.DataFrame([{'chain_id': c, **v} for c, v in con['contact_order'].items()])
    inter = results.get('interactions')
    if _ok(inter):
        t['hydrogen_bonds'] = pd.DataFrame([{'donor': _res(h['donor']), 'donor_atom': h['donor_atom'], 'acceptor': _res(h['acceptor']),
                                             'acceptor_atom': h['acceptor_atom'], 'distance': h['distance'], 'type': h['type'],
                                             'method': h['method'], 'dssp_energy': h['energy']} for h in inter['hydrogen_bonds']])
        t['salt_bridges'] = pd.DataFrame([{'anion': _res(x['anion']), 'cation': _res(x['cation']), 'distance': x['distance'],
                                           'interchain': x['interchain']} for x in inter['salt_bridges']])
        t['disulfides'] = pd.DataFrame([{'cys_1': _res(x['residue_1']), 'cys_2': _res(x['residue_2']), 'sg_sg': x['distance']}
                                        for x in inter['disulfides']])
        t['aromatic_pairs'] = pd.DataFrame([{'ring_1': _res(x['residue_1']), 'ring_2': _res(x['residue_2']), 'distance': x['distance'],
                                             'angle': x['angle'], 'geometry': x['geometry']} for x in inter['aromatic']])
        t['cation_pi'] = pd.DataFrame([{'cation': _res(x['cation']), 'ring': _res(x['ring']), 'distance': x['distance']}
                                       for x in inter['cation_pi']])
        t['hydrophobic_clusters'] = pd.DataFrame([{'cluster': k, 'size': c['size'], 'members': ' '.join(_res(r) for r in c['residues'])}
                                                  for k, c in enumerate(inter['hydrophobic']['clusters'], start=1)])
    if isinstance(results.get('interfaces'), list) and results['interfaces']:
        t['interfaces'] = pd.DataFrame([{k: it[k] for k in ('chain_a', 'chain_b', 'sasa_a', 'sasa_b', 'sasa_complex',
                                                            'buried_surface_area', 'interface_area', 'residues_a', 'residues_b')}
                                        for it in results['interfaces']])
        t['interface_residues'] = pd.DataFrame([{'interface': f"{it['chain_a']}-{it['chain_b']}", **r}
                                                for it in results['interfaces'] for r in it['residues']])
    q = results.get('quality')
    if _ok(q) and q.get('rows'):
        t['per_residue_quality'] = pd.DataFrame(q['rows'])
    cb = results.get('cbeta')
    if _ok(cb) and cb.get('rows'):
        t['cbeta_deviation'] = pd.DataFrame(cb['rows'])
    g = results.get('gnm')
    if _ok(g) and g.get('rows'):
        t['gnm'] = pd.DataFrame([{k: r[k] for k in ('chain_id', 'residue_id', 'residue_name', 'msf', 'bfactor', 'slow_mode_1', 'slow_mode_2')}
                                 for r in g['rows']])
    sh = results.get('shape')
    if _ok(sh) and sh.get('chains'):
        t['shape'] = pd.DataFrame([{'chain_id': c, **{k: v for k, v in d.items() if k != 'principal_axes'}}
                                   for c, d in list(sh['chains'].items()) + [('all', sh['whole'])]])
    if isinstance(results.get('ligands'), list) and results['ligands']:
        t['ligands'] = pd.DataFrame([{'ligand': f"{x['residue_name']} {x['chain_id']}{x['residue_id']}", 'heavy_atoms': x['heavy_atoms'],
                                      'site_residues': len(x['residues']), **x['contacts'], 'buried_fraction': x['buried_fraction']}
                                     for x in results['ligands']])
        t['ligand_sites'] = pd.DataFrame([{'ligand': f"{x['residue_name']} {x['chain_id']}{x['residue_id']}", **r}
                                          for x in results['ligands'] for r in x['residues']])
    pk = results.get('pockets')
    if _ok(pk) and pk.get('pockets'):
        t['pockets'] = pd.DataFrame([{'rank': p['rank'], 'volume': p['volume'], 'mean_buriedness': p['mean_buriedness'],
                                      'centre_x': p['centre'][0], 'centre_y': p['centre'][1], 'centre_z': p['centre'][2],
                                      'residues': ' '.join(_res(r) for r in p['residues'])} for p in pk['pockets']])
    seqs = results.get('sequences', {}).get('sequences', [])
    if seqs:
        t['sequences'] = pd.DataFrame(seqs)
    phys = results.get('physicochemical', {})
    if phys.get('properties'):
        t['physicochemical'] = pd.DataFrame([phys['properties']])
        t['amino_acid_composition'] = pd.DataFrame([{'amino_acid': a, 'count': c} for a, c in phys['amino_acid_composition'].items()])
    geo = results.get('geometry', {})
    if isinstance(geo, dict) and geo and 'error' not in geo:
        flat = {k: v for k, v in geo.items() if isinstance(v, (int, float, str))}
        if flat:
            t['geometry'] = pd.DataFrame([flat])
    return {k: v for k, v in t.items() if v is not None and len(v)}
