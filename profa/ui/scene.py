"""
MolViewSpec (MVS) scenes for the Mol* viewer (Sehnal et al. 2021; MolViewSpec, Bittrich et al. 2025).

A scene is a JSON tree built from ProFA results: one representation of the polymer
coloured by a chosen property, optional ligands, waters and a transparent surface,
and labelled C-alpha virtual angles drawn as angle measurements at CA(i-1)-CA(i)-CA(i+1),
which is exactly kappa. The structure is referenced as "profa://structure"; the
viewer component swaps that for the in-browser copy of the file. The same tree,
saved with a real file URL, opens in any MolViewSpec viewer (molstar.org/viewer).
"""

from __future__ import annotations

from collections import defaultdict
from datetime import datetime, timezone
from typing import Any, Dict, List, Optional, Tuple

import numpy as np

STRUCTURE_URL = 'profa://structure'
CHAIN_COLOURS = ['#4e79a7', '#f28e2b', '#59a14f', '#e15759', '#76b7b2', '#edc948', '#b07aa1', '#ff9da7',
                 '#9c755f', '#bab0ac']
SS_COLOURS = {'H': '#D4703A', 'E': '#2e86ab', 'C': '#A3ACB9'}
RAMA_COLOURS = {'Favoured': '#1d3557', 'Allowed': '#f4a261', 'Outlier': '#e63946'}
PLDDT_COLOURS = [('Very high (> 90)', '#0053d6', 90, 101), ('Confident (70–90)', '#65cbf3', 70, 90),
                 ('Low (50–70)', '#ffdb13', 50, 70), ('Very low (< 50)', '#ff7d45', -1, 50)]
CLASS_COLOURS = {'Hydrophobic': '#e9c46a', 'Aromatic': '#f4a261', 'Polar': '#2a9d8f', 'Positive': '#3a86ff',
                 'Negative': '#e63946', 'Special (G, P, C)': '#8d99ae'}
RESIDUE_CLASS = {**{r: 'Hydrophobic' for r in ('ALA', 'VAL', 'LEU', 'ILE', 'MET')},
                 **{r: 'Aromatic' for r in ('PHE', 'TRP', 'TYR')},
                 **{r: 'Polar' for r in ('SER', 'THR', 'ASN', 'GLN', 'HIS')},
                 'LYS': 'Positive', 'ARG': 'Positive', 'ASP': 'Negative', 'GLU': 'Negative',
                 'GLY': 'Special (G, P, C)', 'PRO': 'Special (G, P, C)', 'CYS': 'Special (G, P, C)'}
# 9 bins of a blue-white-red ramp for continuous values
RAMP = ['#2166ac', '#4393c3', '#92c5de', '#d1e5f0', '#f7f7f7', '#fddbc7', '#f4a582', '#d6604d', '#b2182b']
FLAG_COLOURS = {'compressed': '#7b2cbf', 'extended': '#f77f00', 'rare angle-torsion pair': '#2a9d8f'}
NEUTRAL = '#d9d9d9'

COLOUR_SCHEMES = {
    'chain': 'Chain', 'secondary': 'Secondary structure (ProFA DSSP)', 'residue_class': 'Residue class',
    'kappa': 'Cα virtual bond angle κ', 'kappa_percentile': 'κ reference percentile', 'flags': 'Unusual Cα angles',
    'ramachandran': 'Ramachandran evaluation', 'bfactor': 'B-factor or pLDDT', 'hydropathy': 'Hydropathy (Kyte–Doolittle)',
    'flexibility': 'GNM flexibility', 'exposure': 'Relative solvent exposure', 'interface': 'Interface residues',
    'pocket': 'Predicted pocket', 'ligand_site': 'Ligand binding site', 'uniform': 'Single colour',
}
REPRESENTATIONS = {'cartoon': 'Cartoon', 'putty': 'Putty', 'backbone': 'Backbone trace', 'ball_and_stick': 'Ball and stick',
                   'spacefill': 'Spacefill', 'surface': 'Molecular surface', 'line': 'Lines'}
KD = {'ILE': 4.5, 'VAL': 4.2, 'LEU': 3.8, 'PHE': 2.8, 'CYS': 2.5, 'MET': 1.9, 'ALA': 1.8, 'GLY': -0.4, 'THR': -0.7,
      'SER': -0.8, 'TRP': -0.9, 'TYR': -1.3, 'PRO': -1.6, 'HIS': -3.2, 'GLU': -3.5, 'GLN': -3.5, 'ASP': -3.5,
      'ASN': -3.5, 'LYS': -3.9, 'ARG': -4.5}


def selector(chain_id: str, residue_id: str, atom: Optional[str] = None) -> Dict[str, Any]:
    """MVS component expression for one residue given as ProFA's label (number plus insertion code)."""
    num = ''.join(ch for ch in residue_id if ch.isdigit() or ch == '-')
    ins = residue_id[len(num):]
    sel: Dict[str, Any] = {'auth_asym_id': chain_id, 'auth_seq_id': int(num)}
    if ins:
        sel['pdbx_PDB_ins_code'] = ins
    if atom:
        sel['auth_atom_id'] = atom
    return sel


def _binned(values: Dict[Tuple[str, str], float], lo: float, hi: float, ramp=RAMP, fmt='{:.0f}'):
    """Colour groups and legend for continuous per-residue values."""
    groups = defaultdict(list)
    edges = np.linspace(lo, hi, len(ramp) + 1)
    for key, v in values.items():
        if v is None or not np.isfinite(v):
            continue
        k = int(np.clip(np.searchsorted(edges, v, side='right') - 1, 0, len(ramp) - 1))
        groups[ramp[k]].append(key)
    legend = [(f"{fmt.format(edges[k])}–{fmt.format(edges[k + 1])}", ramp[k]) for k in range(len(ramp))]
    return dict(groups), legend


def colour_groups(scheme: str, residues: List[Dict[str, Any]], results: Dict[str, Any],
                  pocket_rank: int = 1, uniform: str = '#4e79a7') -> Tuple[Dict[str, List[Tuple[str, str]]], List[Tuple[str, str]], str]:
    """{colour: [(chain, residue), ...]}, legend [(label, colour)] and the base colour for residues not listed."""
    keys = [(r['chain_id'], r['residue_id']) for r in residues]
    names = {(r['chain_id'], r['residue_id']): r['residue_name'] for r in residues}
    groups: Dict[str, List[Tuple[str, str]]] = defaultdict(list)
    base = NEUTRAL
    if scheme == 'chain':
        chains = sorted({k[0] for k in keys})
        cmap = {c: CHAIN_COLOURS[i % len(CHAIN_COLOURS)] for i, c in enumerate(chains)}
        for k in keys:
            groups[cmap[k[0]]].append(k)
        return dict(groups), [(f"Chain {c}", cmap[c]) for c in chains], base
    if scheme == 'secondary':
        ss = {(r['chain_id'], r['residue_id']): r['ss3'] for r in results.get('secondary', {}).get('residues', [])}
        for k in keys:
            groups[SS_COLOURS[ss.get(k, 'C')]].append(k)
        return dict(groups), [('Helix', SS_COLOURS['H']), ('Strand', SS_COLOURS['E']), ('Coil', SS_COLOURS['C'])], base
    if scheme == 'residue_class':
        for k in keys:
            groups[CLASS_COLOURS.get(RESIDUE_CLASS.get(names[k], ''), NEUTRAL)].append(k)
        return dict(groups), list(CLASS_COLOURS.items()), base
    if scheme == 'hydropathy':
        g, legend = _binned({k: KD.get(names[k]) for k in keys}, -4.5, 4.5, RAMP[::-1], '{:.1f}')
        return g, legend, base
    ca = {(r['chain_id'], r['residue_id']): r for r in results.get('ca_geometry', {}).get('rows', [])}
    if scheme == 'kappa':
        g, legend = _binned({k: ca[k]['kappa'] for k in keys if k in ca}, 80, 150)
        return g, legend + [('No κ (chain end or break)', NEUTRAL)], base
    if scheme == 'kappa_percentile':
        g, legend = _binned({k: ca[k].get('kappa_percentile') for k in keys if k in ca}, 0, 100)
        return g, legend + [('No κ', NEUTRAL)], base
    if scheme == 'flags':
        for k in keys:
            f = ca.get(k, {}).get('flag')
            if f:
                groups[FLAG_COLOURS[f]].append(k)
        return dict(groups), [(f.capitalize(), c) for f, c in FLAG_COLOURS.items()] + [('Typical', '#e0e0e0')], '#e0e0e0'
    if scheme == 'ramachandran':
        rm = {(r['chain_id'], r['residue_id']): r['evaluation'] for r in results.get('ramachandran', {}).get('rows', [])}
        for k in keys:
            if k in rm:
                groups[RAMA_COLOURS[rm[k]]].append(k)
        return dict(groups), list(RAMA_COLOURS.items()) + [('No φ/ψ', NEUTRAL)], base
    if scheme == 'bfactor':
        q = results.get('quality', {})
        rows = {(r['chain_id'], r['residue_id']): r for r in q.get('rows', [])} if isinstance(q, dict) else {}
        if q.get('predicted'):
            for k in keys:
                v = rows.get(k, {}).get('plddt')
                for label, col, a, b in PLDDT_COLOURS:
                    if v is not None and a < v <= b:
                        groups[col].append(k)
            return dict(groups), [(label, col) for label, col, _, _ in PLDDT_COLOURS], base
        vals = {k: rows[k]['ca_b'] for k in keys if k in rows}
        if vals:
            v = np.array(list(vals.values()))
            g, legend = _binned(vals, float(np.percentile(v, 2)), float(np.percentile(v, 98)))
            return g, [(f"B {l} Å²", c) for l, c in legend], base
        return {}, [], base
    if scheme == 'flexibility':
        gnm = results.get('gnm', {})
        vals = {(r['chain_id'], r['residue_id']): r['msf'] for r in gnm.get('rows', [])} if isinstance(gnm, dict) else {}
        if vals:
            v = np.array(list(vals.values())); mx = float(v.max())
            g, legend = _binned({k: x / mx for k, x in vals.items()}, 0, 1, fmt='{:.1f}')
            return g, [(f"{l} of maximum", c) for l, c in legend], base
        return {}, [], base
    if scheme == 'exposure':
        s = results.get('surface', {})
        vals = {(r['chain_id'], r['residue_id']): r['relative_sasa'] for r in s.get('rows', [])} if isinstance(s, dict) else {}
        g, legend = _binned({k: min(1.0, v) for k, v in vals.items() if v is not None}, 0, 1, RAMP[::-1], '{:.1f}')
        return g, [(f"rSASA {l}", c) for l, c in legend], base
    if scheme == 'interface':
        items = results.get('interfaces') if isinstance(results.get('interfaces'), list) else []
        cols = CHAIN_COLOURS
        legend = []
        for i, it in enumerate(items):
            col = cols[i % len(cols)]
            legend.append((f"{it['chain_a']}–{it['chain_b']} interface", col))
            for r in it['residues']:
                groups[col].append((r['chain_id'], r['residue_id']))
        return dict(groups), legend + [('Not at an interface', '#eeeeee')], '#eeeeee'
    if scheme == 'pocket':
        pk = results.get('pockets', {})
        for p in (pk.get('pockets', []) if isinstance(pk, dict) else []):
            if p['rank'] == pocket_rank:
                groups['#e76f51'] = [(r['chain_id'], r['residue_id']) for r in p['residues']]
        return dict(groups), [(f"Pocket {pocket_rank} lining", '#e76f51'), ('Other residues', '#eeeeee')], '#eeeeee'
    if scheme == 'ligand_site':
        ligs = results.get('ligands') if isinstance(results.get('ligands'), list) else []
        for x in ligs:
            for r in x['residues']:
                groups['#2a9d8f'].append((r['chain_id'], r['residue_id']))
        return dict(groups), [('Within 4 Å of a ligand', '#2a9d8f'), ('Other residues', '#eeeeee')], '#eeeeee'
    return {}, [('All residues', uniform)], uniform


def _node(kind: str, params: Optional[Dict[str, Any]] = None, children: Optional[List] = None) -> Dict[str, Any]:
    n: Dict[str, Any] = {'kind': kind}
    if params:
        n['params'] = params
    if children:
        n['children'] = children
    return n


def _mix(hex_colour: str, other: str, t: float) -> str:
    a = [int(hex_colour[i:i + 2], 16) for i in (1, 3, 5)]
    b = [int(other[i:i + 2], 16) for i in (1, 3, 5)]
    return '#' + ''.join(f'{round(x + (y - x) * t):02x}' for x, y in zip(a, b))


def _is_dark(hex_colour: str) -> bool:
    r, g, b = (int(hex_colour[i:i + 2], 16) / 255 for i in (1, 3, 5))
    return 0.2126 * r + 0.7152 * g + 0.0722 * b < 0.45


def angle_label(chain: str, centre: str, kappa: float, residue_name: str = '', multi_chain: bool = False) -> str:
    """'TRP 6  κ 85.6°' (with 'A:' before the residue when the structure has several chains)."""
    where = f"{chain}:" if multi_chain else ''
    who = f"{where}{residue_name.title() if residue_name else ''} {centre}".strip()
    return f"{who}  κ {kappa:.1f}°"


def label_size_for(results: Dict[str, Any]) -> float:
    """Label height in angstroms, scaled to the structure so labels stay legible without covering a small protein."""
    shp = results.get('shape') or {}
    rg = (shp.get('whole') or {}).get('rg') if isinstance(shp, dict) else None
    if not rg:                                     # no shape analysis: estimate Rg from the residue count (2.2 N^0.38 Å)
        n = len((results.get('ca_geometry') or {}).get('rows', []))
        rg = 2.2 * n ** 0.38 if n else None
    return float(min(3.4, max(1.9, 0.18 * rg))) if rg else 2.6


def angle_primitive(chain: str, prev: str, centre: str, nxt: str, kappa: float, colour: str = '#e63946',
                    residue_name: str = '', multi_chain: bool = False, dark: bool = False, size: float = 2.6) -> Dict[str, Any]:
    text = _mix(colour, '#ffffff', 0.55) if dark else _mix(colour, '#000000', 0.38)
    return _node('primitive', {'kind': 'angle_measurement', 'a': selector(chain, prev, 'CA'), 'b': selector(chain, centre, 'CA'),
                               'c': selector(chain, nxt, 'CA'),
                               'label_template': angle_label(chain, centre, kappa, residue_name, multi_chain),
                               'label_size': round(size, 2), 'label_color': text, 'vector_color': colour, 'section_color': colour,
                               'vector_radius': 0.2, 'section_radius': 1.6})


def _angle_atoms(rows_and_colours) -> List[Dict[str, Any]]:
    """Small spheres on the three C-alpha atoms of each labelled angle, in the angle's colour."""
    by_colour = defaultdict(list)
    for r, c in rows_and_colours:
        for rid in (r['previous'], r['residue_id'], r['next']):
            by_colour[c].append(selector(r['chain_id'], rid, 'CA'))
    out = []
    for c, sels in by_colour.items():
        out.append(_node('component', {'selector': sels}, [
            _node('representation', {'type': 'spacefill', 'size_factor': 0.3}, [_node('color', {'color': c})])]))
    return out


def _labelled_primitives(prims: List[Dict[str, Any]], dark: bool) -> Dict[str, Any]:
    """Primitives group whose labels are bold, sit on an opaque panel and are drawn in front of the cartoon."""
    node = _node('primitives', {'color': '#e63946', 'label_color': '#111111', 'opacity': 1.0, 'label_show_tether': True,
                                'label_tether_length': 1.2, 'label_attachment': 'bottom-center',
                                'label_background_color': '#1a2436' if dark else '#ffffff'}, prims)
    node['custom'] = {'molstar_label_params': {'fontWeight': 'bold', 'backgroundOpacity': 0.92, 'backgroundMargin': 0.3,
                                               'borderWidth': 0, 'offsetZ': 10}}
    return node


def build_scene(fmt: str, model_index: int, residues: List[Dict[str, Any]], results: Dict[str, Any], *,
                representation: str = 'cartoon', scheme: str = 'secondary', show_ligands: bool = True,
                show_waters: bool = False, surface_overlay: bool = False, surface_opacity: float = 0.35,
                label_smallest: int = 0, label_flagged: bool = False, focus: Optional[Tuple[str, str]] = None,
                background: str = '#ffffff', pocket_rank: int = 1, uniform: str = '#4e79a7',
                size_factor: float = 1.0, show_pocket_points: bool = False) -> Tuple[Dict[str, Any], List[Tuple[str, str]]]:
    """Returns (MVS JSON document, legend)."""
    groups, legend, base = colour_groups(scheme, residues, results, pocket_rank, uniform)
    rep_params = {'type': representation}
    if representation in ('cartoon', 'putty', 'backbone', 'ball_and_stick', 'spacefill'):
        rep_params['size_factor'] = size_factor
    if representation in ('ball_and_stick', 'spacefill', 'line'):
        rep_params['ignore_hydrogens'] = True
    colours = [_node('color', {'color': base})]
    for col, members in groups.items():
        if members:
            colours.append(_node('color', {'color': col, 'selector': [selector(c, r) for c, r in members]}))
    poly = _node('component', {'selector': 'polymer'}, [_node('representation', rep_params, colours)])
    comps = [poly]
    if surface_overlay and representation != 'surface':
        comps.append(_node('component', {'selector': 'polymer'}, [
            _node('representation', {'type': 'surface'}, [_node('color', {'color': '#bfc7d5'}),
                                                          _node('opacity', {'opacity': float(surface_opacity)})])]))
    if show_ligands:
        comps.append(_node('component', {'selector': 'ligand'}, [
            _node('representation', {'type': 'ball_and_stick', 'ignore_hydrogens': True}, [_node('color', {'color': '#2b2d42'})])]))
        comps.append(_node('component', {'selector': 'ion'}, [
            _node('representation', {'type': 'spacefill', 'size_factor': 0.6}, [_node('color', {'color': '#6a4c93'})])]))
    if show_waters:
        comps.append(_node('component', {'selector': 'water'}, [
            _node('representation', {'type': 'ball_and_stick', 'size_factor': 0.5}, [_node('color', {'color': '#8ecae6'})])]))
    ca = results.get('ca_geometry', {}).get('rows', [])
    angles = []
    if label_smallest:
        for r in sorted(ca, key=lambda r: r['kappa'])[:label_smallest]:
            angles.append((r, '#e63946'))
    if label_flagged:
        for r in ca:
            if r.get('flag') and all(r is not a for a, _ in angles):
                angles.append((r, FLAG_COLOURS.get(r['flag'], '#7b2cbf')))
    if focus:
        row = next((r for r in ca if (r['chain_id'], r['residue_id']) == tuple(focus)), None)
        if row and all(row is not a for a, _ in angles):
            angles.append((row, '#ff006e'))
    dark = _is_dark(background)
    multi = len({r['chain_id'] for r in ca}) > 1
    prims = [angle_primitive(r['chain_id'], r['previous'], r['residue_id'], r['next'], r['kappa'], c,
                             r.get('residue_name', ''), multi, dark, label_size_for(results)) for r, c in angles]
    comps += _angle_atoms(angles)
    if focus:
        comps.append(_node('component', {'selector': selector(*focus)}, [
            _node('representation', {'type': 'ball_and_stick', 'ignore_hydrogens': True, 'size_factor': 1.2},
                  [_node('color', {'color': '#ff006e'})]),
            _node('focus', {'radius_extent': 9.0})]))
    if show_pocket_points:
        pk = results.get('pockets', {})
        pts = next((p['points'] for p in (pk.get('pockets', []) if isinstance(pk, dict) else []) if p['rank'] == pocket_rank), None)
        if pts is not None:
            sub = np.asarray(pts)[:: max(1, len(pts) // 400)]
            prims += [_node('primitive', {'kind': 'ellipsoid', 'center': [float(x) for x in p], 'radius': 0.35,
                                          'color': '#e76f51'}) for p in sub]
    # angle labels drawn by the viewer as an overlay that follows each C-alpha, so no pose can hide them
    overlay = [{'text': angle_label(r['chain_id'], r['residue_id'], r['kappa'], r.get('residue_name', ''), multi),
                'colour': c, 'xyz': r['ca_xyz']} for r, c in angles if r.get('ca_xyz')]
    children = [_node('structure', {'type': 'model', 'model_index': int(model_index)}, comps + (
        [_labelled_primitives(prims, dark)] if prims else []))]
    root = _node('root', None, [
        _node('canvas', {'background_color': background}),
        _node('download', {'url': STRUCTURE_URL}, [_node('parse', {'format': 'mmcif' if fmt == 'mmcif' else 'pdb'}, children)]),
    ])
    doc = {'metadata': {'version': '1.4', 'timestamp': datetime.now(timezone.utc).isoformat(), 'title': 'ProFA scene', 'description': f'Coloured by {COLOUR_SCHEMES.get(scheme, scheme)}'},
           'root': root}
    if overlay and len(overlay) == len(angles):
        doc['profa_labels'] = overlay
    return doc, legend
