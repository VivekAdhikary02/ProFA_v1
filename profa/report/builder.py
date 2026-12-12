"""
PDF report: the sections a user selects, laid out for reading and printing. Each page has a border, a running
header and page numbers; the first page gives the key numbers and findings; each section opens with a short
note on how to read it, then its figures (Matplotlib) and tables (ReportLab), with justified text.
"""

from __future__ import annotations

import html
import io
from datetime import datetime
from typing import Any, Dict, List

import numpy as np
import pandas as pd

from profa import APP_NAME, APP_VERSION
from profa.report.tables import all_tables, summary

SECTIONS = {
    'summary': 'Summary',
    'structure': 'Structure information',
    'ca_angles': 'Cα virtual bond angles (κ) and torsions (τ)',
    'secondary': 'Secondary structure',
    'ramachandran': 'Ramachandran validation',
    'interactions': 'Interactions',
    'surface': 'Solvent accessibility, contacts and interfaces',
    'quality': 'Model quality and flexibility',
    'ligands': 'Ligands and pockets',
    'shape': 'Shape and compactness',
    'sequence': 'Sequence and physicochemical properties',
}

def highlights(results: Dict[str, Any]) -> List[str]:
    """Plain-language key findings."""
    s = summary(results)
    out = []
    if s['smallest_angle'] is not None:
        out.append(f"The smallest Cα virtual bond angle is {s['smallest_angle']:.2f}° at {s['smallest_at']}.")
    ca = results.get('ca_geometry', {})
    fl = ca.get('flagged', [])
    if s['angles']:
        out.append(f"{len(fl)} of {s['angles']:,} Cα virtual bond angles ({100 * len(fl) / s['angles']:.1f}%) fall outside the "
                   f"{ca.get('low', 0.5):g}–{ca.get('high', 99.5):g} percentile range of the reference"
                   + (": " + ', '.join(f"{r['chain_id']}:{r['residue_name']}{r['residue_id']} ({r['kappa']:.1f}°, {r['flag']})"
                                       for r in fl[:6]) + (' …' if len(fl) > 6 else '') if fl else '.'))
    if s['rama_n']:
        out.append(f"Ramachandran: {s['rama_favoured']:.1f}% of {s['rama_n']:,} residues favoured, {s['rama_outliers']} outlier"
                   f"{'s' if s['rama_outliers'] != 1 else ''}.")
    out.append(f"Secondary structure: {s['helix']:.0f}% helix, {s['strand']:.0f}% strand, {s['coil']:.0f}% coil.")
    if s['predicted'] and s['mean_plddt'] is not None:
        out.append(f"Predicted model with mean pLDDT {s['mean_plddt']:.1f}.")
    if s['cbeta_outliers']:
        out.append(f"{s['cbeta_outliers']} Cβ deviation outlier{'s' if s['cbeta_outliers'] != 1 else ''} (≥ 0.25 Å).")
    if s['chain_breaks']:
        out.append(f"{s['chain_breaks']} chain break{'s' if s['chain_breaks'] != 1 else ''} detected; angles across them were skipped.")
    if isinstance(results.get('interfaces'), list) and results['interfaces']:
        big = max(results['interfaces'], key=lambda x: x['buried_surface_area'])
        out.append(f"Largest chain interface: {big['chain_a']}–{big['chain_b']}, {big['buried_surface_area']:,.0f} Å² buried.")
    if isinstance(results.get('ligands'), list) and results['ligands']:
        out.append("Ligands: " + ', '.join(f"{x['residue_name']} {x['chain_id']}{x['residue_id']}"
                                           + (f" ({100 * x['buried_fraction']:.0f}% buried)" if x['buried_fraction'] is not None else '')
                                           for x in results['ligands'][:6]) + '.')
    if s['rg_ratio']:
        out.append(f"Radius of gyration {s['rg']:.1f} Å, {s['rg_ratio']:.2f} times that expected for a compact globule of this length.")
    return out


# ------------------------------------------------------------------ figures
INK, MUTED, LINE, COBALT, ROSE, TEAL = '#141C2E', '#4A5468', '#C9D1DC', '#2350C7', '#C8325E', '#12867A'
SS_COL = {'H': '#D4703A', 'E': '#2E86AB', 'C': '#A3ACB9'}
FLAG_COL = {'compressed': '#6B4FBB', 'extended': '#D98E04', 'rare angle-torsion pair': '#12867A'}
FIG_W = 6.5                                    # inches: drawn at 16.5 cm, so text keeps its size on the page


def _style():
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 8.5, 'axes.labelsize': 8.5, 'axes.titlesize': 9,
                         'axes.titlelocation': 'left', 'xtick.labelsize': 7.5, 'ytick.labelsize': 7.5, 'legend.fontsize': 7.5,
                         'legend.frameon': False, 'axes.edgecolor': MUTED, 'axes.labelcolor': INK, 'xtick.color': MUTED,
                         'ytick.color': MUTED, 'axes.spines.top': False, 'axes.spines.right': False, 'axes.grid': True,
                         'grid.color': '#E3E8EF', 'grid.linewidth': 0.6, 'axes.axisbelow': True, 'savefig.dpi': 220})
    return plt


def _mpl_figures(results: Dict[str, Any], sections: List[str]) -> Dict[str, bytes]:
    plt = _style()
    from profa.analysis.ca_geometry import load_reference
    from profa.analysis.ramachandran import load_grids
    figs: Dict[str, bytes] = {}

    def save(fig, name):
        buf = io.BytesIO(); fig.savefig(buf, format='png', bbox_inches='tight'); plt.close(fig); figs[name] = buf.getvalue()

    ca = results.get('ca_geometry', {})
    if 'ca_angles' in sections and ca.get('rows'):
        chains = sorted({r['chain_id'] for r in ca['rows']})
        n = len(chains)
        fig, axes = plt.subplots(n, 1, figsize=(FIG_W, 1.55 * n + 0.5), squeeze=False, sharey=True)
        for ax, ch in zip(axes[:, 0], chains):
            rows = [r for r in ca['rows'] if r['chain_id'] == ch]
            x = np.arange(len(rows))
            ax.plot(x, [r['kappa'] for r in rows], color=ROSE, lw=0.8, zorder=2)
            ax.scatter(x, [r['kappa'] for r in rows], c=[SS_COL.get(r.get('ss3') or 'C') for r in rows], s=6, zorder=3, linewidths=0)
            for fl, col in FLAG_COL.items():
                idx = [i for i, r in enumerate(rows) if r.get('flag') == fl]
                if idx:
                    ax.scatter(idx, [rows[i]['kappa'] for i in idx], marker='D', s=28, facecolor='none', edgecolor=col, lw=1.1,
                               zorder=4, label=fl)
            ax.set_ylabel('κ (°)'); ax.set_title(f'Chain {ch}  ({len(rows)} angles)', fontsize=8.5, color=INK)
            ax.set_xlim(-1, max(len(rows), 2)); ax.margins(y=0.08)
        axes[-1, 0].set_xlabel('Residue position along the chain')
        handles = [plt.Line2D([], [], marker='o', ls='', color=c, ms=4, label=l) for l, c in
                   (('helix', SS_COL['H']), ('strand', SS_COL['E']), ('coil', SS_COL['C']))]
        handles += [plt.Line2D([], [], marker='D', ls='', mfc='none', mec=c, ms=5, label=l) for l, c in FLAG_COL.items()
                    if any(r.get('flag') == l for r in ca['rows'])]
        fig.legend(handles=handles, loc='upper center', ncol=len(handles), bbox_to_anchor=(0.5, 1.0 + 0.12 / n))
        fig.tight_layout()
        save(fig, 'angle_profile')
        ref = load_reference()
        fig, ax = plt.subplots(figsize=(5.2, 3.5))
        if ref:
            g = ref['kappa_tau']
            z = np.array(g['pct']['ALL'])
            k = g['kappa_min'] + g['kappa_step'] * (np.arange(g['kappa_bins']) + 0.5)
            tt = g['tau_min'] + g['tau_step'] * (np.arange(g['tau_bins']) + 0.5)
            ax.contourf(tt, k, z, levels=[0.5, 10, 50, 100], colors=['#EEF3FA', '#C9DBF0', '#8FB4DE'])
        pts = [r for r in ca['rows'] if r['tau'] is not None]
        ax.scatter([r['tau'] for r in pts], [r['kappa'] for r in pts], c=[SS_COL.get(r.get('ss3') or 'C') for r in pts], s=10,
                   edgecolor=INK, linewidth=0.25, zorder=3)
        ax.set_xlim(-180, 180); ax.set_ylim(60, 170); ax.set_xticks(range(-180, 181, 60))
        ax.set_xlabel('τ, Cα virtual torsion (°)'); ax.set_ylabel('κ, Cα virtual bond angle (°)'); ax.grid(False)
        save(fig, 'kappa_tau')
    rama = results.get('ramachandran', {})
    if 'ramachandran' in sections and rama.get('rows'):
        grid = load_grids()['general']
        c = -179 + 2 * np.arange(180)
        fig, ax = plt.subplots(figsize=(4.0, 3.9))
        ax.contourf(c, c, grid.T, levels=[0.0005, 0.02, 1.0], colors=['#D8E3F5', '#9DB8E6'])
        cols = {'Favoured': COBALT, 'Allowed': '#D98E04', 'Outlier': '#D62839'}
        for ev, col in cols.items():
            sel = [r for r in rama['rows'] if r['rama_class'] == 'general' and r['evaluation'] == ev]
            if sel:
                ax.scatter([r['phi'] for r in sel], [r['psi'] for r in sel], s=7 if ev != 'Outlier' else 30, color=col,
                           marker='x' if ev == 'Outlier' else 'o', linewidths=1.2 if ev == 'Outlier' else 0,
                           label=f'{ev} ({len(sel)})', zorder=3)
        ax.set_xlim(-180, 180); ax.set_ylim(-180, 180); ax.set_xticks(range(-180, 181, 90)); ax.set_yticks(range(-180, 181, 90))
        ax.set_xlabel('φ (°)'); ax.set_ylabel('ψ (°)'); ax.set_title('General residues', color=INK); ax.grid(False)
        ax.legend(loc='lower right'); ax.set_aspect('equal')
        save(fig, 'ramachandran')
    q = results.get('quality')
    if 'quality' in sections and isinstance(q, dict) and q.get('rows'):
        fig, ax = plt.subplots(figsize=(FIG_W, 2.1))
        key = 'plddt' if q['predicted'] else 'normalised_b'
        y = [r[key] for r in q['rows']]
        ax.plot(y, color=COBALT, lw=0.9)
        if q['predicted']:
            for lo, hi, col in ((90, 100, '#0053D6'), (70, 90, '#65CBF3'), (50, 70, '#FFDB13'), (0, 50, '#FF7D45')):
                ax.axhspan(lo, hi, color=col, alpha=0.12, lw=0)
            ax.set_ylim(0, 100)
        else:
            ax.axhline(2, color=MUTED, ls='--', lw=0.8); ax.text(1, 2.08, 'z = 2', fontsize=7, color=MUTED)
        ax.set_ylabel('pLDDT' if q['predicted'] else 'Normalised Cα B (z)'); ax.set_xlabel('Residue position (all chains, in order)')
        save(fig, 'quality')
    g = results.get('gnm')
    if 'quality' in sections and isinstance(g, dict) and g.get('rows'):
        rows = g['rows']
        msf = np.array([r['msf'] for r in rows]); b = np.array([r['bfactor'] for r in rows])
        fig, ax = plt.subplots(figsize=(FIG_W, 2.1))
        ax.plot(msf / msf.max(), color=COBALT, lw=0.9, label='GNM fluctuation (scaled)')
        if b.max() > b.min():
            ax.plot((b - b.min()) / (b.max() - b.min()), color=TEAL, lw=0.8, label='B-factor or pLDDT (scaled)')
        ax.set_ylabel('Relative value'); ax.set_xlabel('Residue position (all chains, in order)')
        ax.legend(loc='lower center', ncol=2, bbox_to_anchor=(0.5, 1.0))
        save(fig, 'gnm')
    return figs


# ------------------------------------------------------------------ text and labels
NOTES = {
    'summary': "The numbers that describe this structure at a glance, then the findings worth a second look. Each is explained "
               "in its own section below.",
    'ca_angles': "κ is the angle at each residue's Cα between the Cα atoms of its two neighbours; τ is the torsion through four "
                 "consecutive Cα atoms. Helices hold κ near 91° and strands near 120°. Each angle is ranked against 215,403 "
                 "residues of the MolProbity Top8000 set of the same residue type and secondary structure. Diamonds mark angles "
                 "outside the chosen percentile range: compressed (too tight), extended (too open) or a rare combination of κ "
                 "and τ. A flagged angle is rare, not necessarily wrong; check it against the electron density.",
    'secondary': "Secondary structure by DSSP from backbone hydrogen bonds. Helix includes α, 3₁₀ and π helices; strand includes "
                 "β-sheets and isolated bridges; everything else is coil.",
    'ramachandran': "Each point is a residue's backbone torsions φ and ψ. Dark shading is the favoured region (98% of reference "
                    "residues), light shading the allowed region. A good structure has more than 98% favoured and fewer than "
                    "0.2% outliers; each outlier should be checked against the density. The plot shows general residues; the "
                    "table lists outliers of every class.",
    'interactions': "Hydrogen bonds, salt bridges (carboxylate O to Lys, Arg or His N within 4.0 Å), disulfides (SG–SG within "
                    "2.5 Å), aromatic pairs (ring centroids within 7.0 Å), cation–π pairs and hydrophobic clusters, from "
                    "heavy-atom geometry. They show what holds the fold and its chains together.",
    'surface': "Solvent accessible surface area (Shrake–Rupley, probe 1.4 Å, ProtOr radii). A residue is buried below 20% of "
               "its maximum exposure. Relative contact order is the average sequence separation of contacting residues "
               "divided by chain length: higher values mean more long-range contacts. Buried surface area measures how much "
               "surface two chains hide from each other; above about 800 Å² usually indicates a stable interface.",
    'quality': "For crystal structures, normalised B-factors show which residues are more mobile than the rest of their chain "
               "(z above 2 is unusual). For predicted models, pLDDT is AlphaFold's confidence: above 90 very high, 70–90 "
               "confident, below 50 often disordered. The Gaussian network model predicts each residue's fluctuation from the "
               "shape alone; where its peaks match the B-factor peaks, the flexibility is built into the fold.",
    'ligands': "Ligands with the residues within 4.0 Å and how buried each is. Pockets are predicted from the protein's shape "
               "and ranked by volume; they show where a ligand could fit, not whether one binds.",
    'shape': "Radius of gyration (Cα atoms) measures size; the ratio to 2.2·N^0.38 Å compares it with a compact globular protein "
             "of the same length (near 1 is compact, well above 1 is elongated or multi-domain). Asphericity and acylindricity "
             "are in Å² and are zero for a perfect sphere; relative shape anisotropy runs from 0 for a sphere to 1 for a rod.",
    'sequence': "Values for each chain's deposited sequence, as ExPASy ProtParam computes them. The isoelectric point uses "
                "Bjellqvist pKa values. An instability index above 40 suggests a protein may be unstable in the test tube; "
                "a negative GRAVY means an overall hydrophilic sequence.",
}

HEADERS = {
    'chain_id': 'Chain', 'chain_type': 'Type', 'length': 'Length', 'first_residue': 'First', 'last_residue': 'Last',
    'residue_id': 'Residue', 'residue_name': 'Name', 'rank': 'Rank', 'kappa': 'κ (°)', 'tau': 'τ (°)', 'ss3': 'SS',
    'kappa_percentile': 'Percentile', 'flag': 'Flag', 'complementary_angle': 'κ (°)', 'bond_angle': 'κ (°)',
    'phi': 'φ (°)', 'psi': 'ψ (°)', 'omega': 'ω (°)', 'rama_class': 'Class', 'evaluation': 'Verdict',
    'anion': 'Anion', 'cation': 'Cation', 'distance': 'Distance (Å)', 'cys_1': 'Cys 1', 'cys_2': 'Cys 2', 'sg_sg': 'SG–SG (Å)',
    'chain_a': 'Chain A', 'chain_b': 'Chain B', 'sasa_a': 'SASA A (Å²)', 'sasa_b': 'SASA B (Å²)', 'sasa_complex': 'SASA AB (Å²)',
    'buried_surface_area': 'Buried (Å²)', 'n_contacts': 'Contacts', 'relative_contact_order': 'Relative CO',
    'absolute_contact_order': 'Absolute CO', 'ligand': 'Ligand', 'heavy_atoms': 'Heavy atoms', 'site_residues': 'Site residues',
    'buried_fraction': 'Buried fraction', 'pocket': 'Pocket', 'volume': 'Volume (Å³)', 'mean_buriedness': 'Mean buriedness',
    'n_residues': 'Residues', 'residues': 'Residues', 'rg': 'Rg (Å)', 'expected_rg': 'Expected Rg (Å)', 'rg_ratio': 'Rg ratio',
    'asphericity': 'Asphericity (Å²)', 'acylindricity': 'Acylindricity (Å²)', 'anisotropy': 'Shape anisotropy (0–1)',
    'dmax': 'Longest Cα distance (Å)', 'molecular_weight': 'Mass (Da)', 'isoelectric_point': 'pI',
    'bond_angle_deg': 'κ (°)', 'rco': 'Relative contact order', 'aco': 'Absolute contact order', 'contacts': 'Contacts',
    'interface_area': 'Interface area (Å²)', 'residues_a': 'Residues A', 'residues_b': 'Residues B', 'interchain': 'Between chains',
    'polar': 'Polar', 'hydrophobic': 'Hydrophobic', 'ionic': 'Ionic', 'metal': 'Metal', 'contour': 'Contour level',
    'centre_x': 'Centre x (Å)', 'centre_y': 'Centre y (Å)', 'centre_z': 'Centre z (Å)',
}


def _header(c: str) -> str:
    if c in HEADERS:
        return HEADERS[c]
    return c.replace('_', ' ').capitalize() if c == c.lower() else c     # names already written for readers stay as they are


def _fmt(v) -> str:
    if v is None or (isinstance(v, float) and np.isnan(v)):
        return '–'
    if isinstance(v, (float, np.floating)):
        a = abs(v)
        return f"{v:,.0f}" if a >= 1000 else f"{v:.2f}" if a >= 1 or a == 0 else f"{v:.3f}"
    if isinstance(v, (bool, np.bool_)):
        return 'yes' if v else 'no'
    return str(v)


# ------------------------------------------------------------------ PDF
def build_pdf(results: Dict[str, Any], sections: List[str], title: str = '', notes: str = '') -> bytes:
    from reportlab.lib import colors
    from reportlab.lib.enums import TA_CENTER, TA_JUSTIFY, TA_LEFT
    from reportlab.lib.pagesizes import A4
    from reportlab.lib.styles import ParagraphStyle
    from reportlab.lib.units import cm
    from reportlab.pdfbase import pdfmetrics
    from reportlab.pdfbase.ttfonts import TTFont
    from reportlab.platypus import (Image, KeepTogether, Paragraph, SimpleDocTemplate, Spacer, Table, TableStyle)

    font, bold = 'Helvetica', 'Helvetica-Bold'
    try:                                                      # DejaVu has the Greek letters and symbols used in the text
        import matplotlib
        from pathlib import Path
        d = Path(matplotlib.get_data_path()) / 'fonts' / 'ttf'
        pdfmetrics.registerFont(TTFont('DejaVu', str(d / 'DejaVuSans.ttf')))
        pdfmetrics.registerFont(TTFont('DejaVu-Bold', str(d / 'DejaVuSans-Bold.ttf')))
        font, bold = 'DejaVu', 'DejaVu-Bold'
    except Exception:
        pass
    C = lambda h: colors.HexColor(h)
    body = ParagraphStyle('body', fontName=font, fontSize=9.5, leading=13.6, alignment=TA_JUSTIFY, textColor=C(INK))
    note = ParagraphStyle('note', parent=body, fontSize=8.8, leading=12.4, textColor=C('#2B3446'))
    bullet = ParagraphStyle('bullet', parent=body, leftIndent=11, bulletIndent=0, spaceAfter=3)
    cap = ParagraphStyle('cap', parent=body, fontSize=8, leading=10.8, textColor=C(MUTED), alignment=TA_JUSTIFY, spaceAfter=8)
    h1 = ParagraphStyle('h1', fontName=bold, fontSize=20, leading=24, textColor=C(INK), alignment=TA_LEFT)
    sub = ParagraphStyle('sub', fontName=font, fontSize=9.5, leading=13, textColor=C(MUTED))
    h2 = ParagraphStyle('h2', fontName=bold, fontSize=13, leading=16, textColor=C(INK), spaceBefore=4, spaceAfter=2)
    h3 = ParagraphStyle('h3', fontName=bold, fontSize=9.5, leading=12, textColor=C(INK), spaceBefore=6, spaceAfter=4)
    cell = ParagraphStyle('cell', fontName=font, fontSize=8, leading=10, alignment=TA_CENTER, textColor=C(INK))
    hcell = ParagraphStyle('hcell', parent=cell, fontName=bold, textColor=colors.white)
    klab = ParagraphStyle('klab', parent=cell, fontSize=7.8, textColor=C(MUTED))
    kval = ParagraphStyle('kval', parent=cell, fontName=bold, fontSize=14, leading=17)
    ksub = ParagraphStyle('ksub', parent=cell, fontSize=7.3, textColor=C(MUTED))
    W = A4[0] - 2 * 2.2 * cm                                   # text width inside the border

    s = summary(results)
    t = all_tables(results)
    figs = _mpl_figures(results, sections)
    esc = lambda x: html.escape(str(x))
    story: List[Any] = []

    # ---- title block
    story += [Paragraph(esc(title or f"{APP_NAME} report: {s['structure_id']}"), h1), Spacer(1, 4),
              Paragraph(esc(' | '.join(x for x in [
                  str(s['structure_id'] or ''), str(s['method'] or '').capitalize(),
                  f"{s['resolution']} Å" if isinstance(s['resolution'], (int, float)) else '',
                  f"model {s['model_analysed']} of {s['models']}" if (s['models'] or 1) > 1 else '',
                  f"{datetime.now():%d %B %Y}"] if x)), sub), Spacer(1, 10)]
    if notes:
        story += [Paragraph(esc(notes), body), Spacer(1, 6)]

    def rule():
        tb = Table([['']], colWidths=[W], rowHeights=[2])
        tb.setStyle(TableStyle([('LINEABOVE', (0, 0), (-1, 0), 1.2, C(COBALT))]))
        return tb

    def section(key):
        story.append(Spacer(1, 6))
        story.append(KeepTogether([Paragraph(esc(SECTIONS[key]), h2), rule(), Spacer(1, 4), how_to(NOTES.get(key, ''))]))

    def how_to(text):
        if not text:
            return Spacer(1, 0)
        tb = Table([[Paragraph(f"<b>How to read this.</b> {esc(text)}", note)]], colWidths=[W])
        tb.setStyle(TableStyle([('BACKGROUND', (0, 0), (-1, -1), C('#EEF2FB')),
                                ('LEFTPADDING', (0, 0), (-1, -1), 9), ('RIGHTPADDING', (0, 0), (-1, -1), 9),
                                ('TOPPADDING', (0, 0), (-1, -1), 6), ('BOTTOMPADDING', (0, 0), (-1, -1), 7)]))
        return tb

    def colfmt(series):
        vals = [v for v in series if isinstance(v, (int, float, np.integer, np.floating)) and not isinstance(v, (bool, np.bool_))
                and not (isinstance(v, float) and np.isnan(v))]
        if not vals or len(vals) < len([v for v in series if v is not None]):
            return _fmt
        if all(float(v).is_integer() for v in vals):
            return lambda v: _fmt(v) if v is None or (isinstance(v, float) and np.isnan(v)) else f"{int(v):,}"
        top = max(abs(float(v)) for v in vals)
        dec = 0 if top >= 1000 else 2 if top >= 1 else 3
        return lambda v: _fmt(v) if v is None or (isinstance(v, float) and np.isnan(v)) else f"{float(v):,.{dec}f}"

    def table(df: pd.DataFrame, max_rows=40, caption=None):
        if df is None or df.empty:
            return
        d = df.head(max_rows)
        fmts = [colfmt(d[c].tolist()) for c in d.columns]
        heads = [_header(c) for c in d.columns]
        body_rows = [[f(v) for f, v in zip(fmts, row)] for row in d.itertuples(index=False)]
        # widths follow the longest header word and the longest value of each column, then fill the text width
        need = []
        for j, h in enumerate(heads):
            longest_word = max(len(w) for w in h.split()) if h.split() else 1
            longest_val = max([len(r[j][:40]) for r in body_rows] + [1])
            need.append(max(longest_word * 1.05, min(longest_val, 28), 3))
        widths = [W * n_ / sum(need) for n_ in need]
        data = [[Paragraph(esc(h), hcell) for h in heads]] + [[Paragraph(esc(v)[:90], cell) for v in r] for r in body_rows]
        tb = Table(data, repeatRows=1, colWidths=widths, hAlign='CENTER')
        st_ = [('GRID', (0, 0), (-1, -1), 0.6, C('#9AA6B8')), ('BOX', (0, 0), (-1, -1), 1.0, C('#5B6779')),
               ('BACKGROUND', (0, 0), (-1, 0), C('#24345C')), ('VALIGN', (0, 0), (-1, -1), 'MIDDLE'),
               ('TOPPADDING', (0, 0), (-1, -1), 3.5), ('BOTTOMPADDING', (0, 0), (-1, -1), 3.5),
               ('LEFTPADDING', (0, 0), (-1, -1), 3), ('RIGHTPADDING', (0, 0), (-1, -1), 3)]
        st_ += [('BACKGROUND', (0, i), (-1, i), C('#F3F6FA')) for i in range(2, len(data), 2)]
        tb.setStyle(TableStyle(st_))
        story.append(tb)
        more = f" Showing the first {max_rows} of {len(df):,} rows; the full table is in the Excel workbook." if len(df) > max_rows else ''
        if caption or more:
            story.append(Spacer(1, 3)); story.append(Paragraph(esc((caption or '') + more), cap))
        else:
            story.append(Spacer(1, 8))

    def image(name, caption, width_cm=16.5):
        if name not in figs:
            return
        img = Image(io.BytesIO(figs[name]))
        r = img.imageHeight / img.imageWidth
        img.drawWidth = width_cm * cm; img.drawHeight = width_cm * cm * r; img.hAlign = 'CENTER'
        story.append(KeepTogether([img, Spacer(1, 3), Paragraph(esc(caption), cap)]))

    def keygrid(cells):
        cells = [c for c in cells if c[1] not in (None, '', '–')]
        per = 4
        rows = [cells[i:i + per] for i in range(0, len(cells), per)]
        data = []
        for r in rows:
            r = r + [('', '', '')] * (per - len(r))
            data.append([[Paragraph(esc(a), klab), Paragraph(esc(b), kval), Paragraph(esc(c or ''), ksub)] for a, b, c in r])
        tb = Table(data, colWidths=[W / per] * per, hAlign='CENTER')
        tb.setStyle(TableStyle([('GRID', (0, 0), (-1, -1), 0.6, C('#9AA6B8')), ('BOX', (0, 0), (-1, -1), 1.0, C('#5B6779')),
                                ('VALIGN', (0, 0), (-1, -1), 'MIDDLE'), ('BACKGROUND', (0, 0), (-1, -1), C('#F7F9FC')),
                                ('TOPPADDING', (0, 0), (-1, -1), 7), ('BOTTOMPADDING', (0, 0), (-1, -1), 8)]))
        story.append(tb); story.append(Spacer(1, 8))

    # ---- sections
    if 'summary' in sections:
        section('summary')
        res = s['resolution']
        keygrid([
            ('Residues', f"{s['residues']:,}" if s['residues'] else None, f"{s['chains']} chain{'s' if s['chains'] != 1 else ''}"),
            ('Smallest Cα angle', f"{s['smallest_angle']:.1f}°" if s['smallest_angle'] is not None else None, s['smallest_at']),
            ('Unusual Cα angles', f"{s['unusual_angles']}", f"of {s['angles']:,}" if s['angles'] else None),
            ('Ramachandran favoured', f"{s['rama_favoured']:.1f}%" if s['rama_favoured'] is not None else None,
             f"{s['rama_outliers']} outlier{'s' if s['rama_outliers'] != 1 else ''}" if s['rama_n'] else None),
            ('Helix / strand', f"{s['helix']:.0f}% / {s['strand']:.0f}%", None),
            ('Mean pLDDT' if s['predicted'] else 'Resolution',
             f"{s['mean_plddt']:.1f}" if s['predicted'] and s['mean_plddt'] is not None else (f"{res} Å" if isinstance(res, (int, float)) else None), None),
            ('Radius of gyration', f"{s['rg']:.1f} Å" if s['rg'] else None, f"{s['rg_ratio']:.2f} × expected" if s['rg_ratio'] else None),
            ('Molecular weight', f"{s['molecular_weight'] / 1000:,.1f} kDa" if s['molecular_weight'] else None,
             f"pI {s['pi']:.2f}" if s['pi'] else None),
        ])
        story.append(Paragraph('What stands out', h3))
        for h in highlights(results):
            story.append(Paragraph(esc(h), bullet, bulletText='•'))
    if 'structure' in sections and 'chains' in t:
        section('structure')
        story.append(Paragraph(esc(f"Method: {str(s['method']).capitalize()}. Resolution: {s['resolution']}. Atoms: {s['atoms']:,}. "
                                   f"Models: {s['models']}."), body)); story.append(Spacer(1, 6))
        table(t['chains'].drop(columns=['sequence'], errors='ignore'), caption='Chains in the analysed model.')
    ca = results.get('ca_geometry', {})
    if 'ca_angles' in sections and ca.get('rows'):
        section('ca_angles')
        image('angle_profile', 'κ along each chain. Points are coloured by secondary structure; diamonds mark unusual angles.')
        image('kappa_tau', 'κ against τ for every residue. Shading holds 50% (darkest), 90% and 99.5% of reference residues; '
                           'points outside the shading are rare.', 13)
        if 'smallest_bond_angles' in t:
            sm = t['smallest_bond_angles'].copy()
            ref = {(r['chain_id'], r['residue_id']): r for r in ca['rows']}
            sm['ss3'] = [ref.get((c, str(r)), {}).get('ss3') for c, r in zip(sm['chain_id'], sm['residue_id'])]
            sm['kappa_percentile'] = [ref.get((c, str(r)), {}).get('kappa_percentile') for c, r in zip(sm['chain_id'], sm['residue_id'])]
            story.append(Paragraph('Ten smallest Cα virtual bond angles', h3)); table(sm)
        if ca.get('flagged'):
            df = t['ca_virtual_geometry']
            story.append(Paragraph('Unusual angles', h3))
            table(df[df['flag'].astype(bool)][['chain_id', 'residue_id', 'residue_name', 'kappa', 'tau', 'ss3', 'kappa_percentile', 'flag']])
    if 'secondary' in sections and results.get('secondary', {}).get('residues'):
        f = results['secondary']['fractions']
        section('secondary')
        keygrid([('Helix', f"{100 * f['H']:.1f}%", None), ('Strand', f"{100 * f['E']:.1f}%", None), ('Coil', f"{100 * f['C']:.1f}%", None),
                 ('Residues assigned', f"{len(results['secondary']['residues']):,}", None)])
    rama = results.get('ramachandran', {})
    if 'ramachandran' in sections and rama.get('rows'):
        p = rama['percent']
        section('ramachandran')
        keygrid([('Residues evaluated', f"{rama['n']:,}", None), ('Favoured', f"{p['Favoured']:.1f}%", None),
                 ('Allowed', f"{p['Allowed']:.1f}%", None), ('Outliers', f"{p['Outlier']:.2f}%", f"{rama['counts']['Outlier']} residue{'s' if rama['counts']['Outlier'] != 1 else ''}")])
        image('ramachandran', 'φ and ψ of general residues (not Gly, Pro, pre-Pro, Ile or Val) on the MolProbity Top8000 contours.', 9.5)
        if rama['outliers']:
            story.append(Paragraph('Outliers', h3))
            table(t['ramachandran'][t['ramachandran']['evaluation'] == 'Outlier'])
    inter = results.get('interactions')
    if 'interactions' in sections and isinstance(inter, dict) and 'summary' in inter:
        sm = inter['summary']
        section('interactions')
        keygrid([('Hydrogen bonds', f"{sm['hydrogen_bonds']:,}", f"{sm['backbone_hbonds']:,} backbone"),
                 ('Salt bridges', f"{sm['salt_bridges']}", None), ('Disulfides', f"{sm['disulfides']}", None),
                 ('Aromatic pairs', f"{sm['aromatic']}", None), ('Cation–π pairs', f"{sm['cation_pi']}", None),
                 ('Largest hydrophobic cluster', f"{sm['largest_hydrophobic_cluster']}", 'residues')])
        for name, label in (('salt_bridges', 'Salt bridges'), ('disulfides', 'Disulfides')):
            if name in t and not t[name].empty:
                story.append(Paragraph(label, h3)); table(t[name], 30)
    if 'surface' in sections:
        section('surface')
        surf = results.get('surface')
        if isinstance(surf, dict) and 'total' in surf:
            keygrid([('Total SASA', f"{surf['total']:,.0f} Å²", None), ('Polar', f"{surf['polar']:,.0f} Å²", None),
                     ('Apolar', f"{surf['apolar']:,.0f} Å²", None), ('Residues buried', f"{100 * surf['buried_fraction']:.1f}%", None)])
        for name, label in (('contact_order', 'Contact order by chain'), ('interfaces', 'Chain interfaces')):
            if name in t and not t[name].empty:
                story.append(Paragraph(label, h3)); table(t[name])
    q = results.get('quality')
    if 'quality' in sections and isinstance(q, dict) and q.get('rows'):
        section('quality')
        image('quality', 'pLDDT along the model, with the AlphaFold DB confidence bands.' if q['predicted'] else
              'Cα B-factor as a z-score within each chain; the dashed line marks z = 2.')
        g = results.get('gnm')
        if isinstance(g, dict) and g.get('rows'):
            r_ = g.get('bfactor_correlation')
            image('gnm', 'Predicted fluctuation from the Gaussian network model (blue) and the B-factor or pLDDT column (teal), '
                         'each scaled to 0–1.' + (f' Correlation r = {r_:.2f}.' if r_ is not None else ''))
    if 'ligands' in sections:
        section('ligands')
        for name, label in (('ligands', 'Ligands'), ('pockets', 'Predicted pockets')):
            if name in t and not t[name].empty:
                story.append(Paragraph(label, h3)); table(t[name].drop(columns=['residues'], errors='ignore'))
    if 'shape' in sections and 'shape' in t:
        section('shape'); table(t['shape'])
    if 'sequence' in sections and 'physicochemical' in t:
        pr = results['physicochemical']['properties']
        section('sequence')
        keygrid([('Molecular weight', f"{pr['molecular_weight']:,.1f} Da", 'all chains'),
                 ('Isoelectric point', f"{pr['isoelectric_point']:.2f}", 'Bjellqvist pKa values'),
                 ('Chains', f"{len(results.get('sequences', {}).get('sequences', []))}", None)])
        seqs = results.get('sequences', {}).get('sequences', [])
        if seqs:
            from profa.analysis.sequence_extras import chain_properties
            rows = []
            for q_ in seqs:
                pp = chain_properties(q_.get('analysed') or q_['sequence'])
                rows.append({'Chain': q_['chain_id'], 'Sequence used': (q_.get('source') or 'modelled residues').capitalize(),
                             'Residues': q_['length'], 'Mass (Da)': q_['molecular_weight'], 'GRAVY': pp.get('gravy'),
                             'Instability': pp.get('instability_index'), 'Aliphatic index': pp.get('aliphatic_index'),
                             'ε280 (M⁻¹ cm⁻¹)': pp.get('extinction_cystines')})
            story.append(Paragraph('By chain', h3))
            table(pd.DataFrame(rows), caption='ε280 assumes all cysteines form cystines; GRAVY below zero is hydrophilic; '
                                              'instability above 40 suggests an unstable protein.')

    # ---- page furniture: border, running header, page numbers
    sid = s['structure_id'] or ''

    def page(canvas, doc):
        canvas.saveState()
        w, h = A4
        canvas.setStrokeColor(C('#5B6779')); canvas.setLineWidth(0.9)
        canvas.roundRect(1.2 * cm, 1.2 * cm, w - 2.4 * cm, h - 2.4 * cm, 6, stroke=1, fill=0)
        canvas.setStrokeColor(C(COBALT)); canvas.setLineWidth(2.2)
        canvas.line(1.2 * cm + 6, h - 1.2 * cm, w - 1.2 * cm - 6, h - 1.2 * cm)
        canvas.setFont(bold, 8.5); canvas.setFillColor(C(INK))
        canvas.drawString(2.2 * cm, h - 1.85 * cm, APP_NAME)
        canvas.setFont(font, 8); canvas.setFillColor(C(MUTED))
        canvas.drawRightString(w - 2.2 * cm, h - 1.85 * cm, f"Structure report: {sid}")
        canvas.setStrokeColor(C(LINE)); canvas.setLineWidth(0.6)
        canvas.line(2.2 * cm, h - 2.05 * cm, w - 2.2 * cm, h - 2.05 * cm)
        canvas.drawString(2.2 * cm, 1.7 * cm, f"{APP_NAME} {APP_VERSION}, {datetime.now():%d %B %Y}")
        canvas.drawRightString(w - 2.2 * cm, 1.7 * cm, f"Page {doc.page}")
        canvas.restoreState()

    buf = io.BytesIO()
    SimpleDocTemplate(buf, pagesize=A4, leftMargin=2.2 * cm, rightMargin=2.2 * cm, topMargin=2.5 * cm, bottomMargin=2.3 * cm,
                      title=title or f"{APP_NAME} report", author=APP_NAME).build(story, onFirstPage=page, onLaterPages=page)
    return buf.getvalue()
