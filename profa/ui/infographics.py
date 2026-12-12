"""
Explanatory graphics for pages that would otherwise be a form and empty space: how a comparison works and how to
read its numbers, what a batch run returns, what one analysis computes, and how the tool is organised. Drawn as
inline SVG and HTML with the design layer's CSS variables, so they follow light and dark mode and scale with text.
"""

from __future__ import annotations

import streamlit as st

from profa.ui.design import esc


def _show(html: str) -> None:
    st.markdown(html, unsafe_allow_html=True)


def _steps(title: str, lead: str, steps) -> str:
    cells = ''.join(
        f'<div class="pf-step"><div class="art">{svg}</div><div class="n">{i}</div>'
        f'<div class="t">{esc(t)}</div><p>{esc(p)}</p></div>' for i, (svg, t, p) in enumerate(steps, 1))
    head = f'<div class="pf-info-h">{esc(title)}</div>' + (f'<p class="pf-info-lead">{esc(lead)}</p>' if lead else '')
    return f'<section class="pf-info">{head}<div class="pf-steps">{cells}</div></section>'


# --------------------------------------------------------------------------------------------- small drawings
_PAIR = """<svg viewBox="0 0 220 96" aria-hidden="true">
<text x="0" y="24" class="lbl">A</text><text x="0" y="80" class="lbl">B</text>
""" + ''.join(f'<circle cx="{28 + 19 * i}" cy="20" r="6.5" class="{"a" if i != 5 else "a gap"}"/>' for i in range(10)) + \
    ''.join(f'<circle cx="{28 + 19 * i + (19 if i >= 5 else 0)}" cy="76" r="6.5" class="b"/>' for i in range(9)) + \
    ''.join(f'<line x1="{28 + 19 * i}" y1="28" x2="{28 + 19 * i + (19 if i >= 5 else 0) - (19 if i > 5 else 0)}" y2="68" class="link"/>'
            for i in range(10) if i != 5) + "</svg>"

_SUPER = """<svg viewBox="0 0 220 96" aria-hidden="true">
<polyline class="tr-a" points="10,70 34,40 58,62 82,30 106,52 130,24 154,46 178,22 206,40"/>
<polyline class="tr-b" points="10,74 34,46 58,60 82,36 106,56 130,32 154,58 178,40 206,62"/>
<circle cx="178" cy="22" r="4" class="pa"/><circle cx="178" cy="40" r="4" class="pb"/>
<line x1="178" y1="26" x2="178" y2="36" class="shift"/>
</svg>"""

_DELTA = "<svg viewBox=\"0 0 220 96\" aria-hidden=\"true\"><line x1=\"6\" y1=\"50\" x2=\"214\" y2=\"50\" class=\"base\"/>" + ''.join(
    f'<rect x="{10 + 13 * i}" y="{50 - max(0, v)}" width="8" height="{abs(v) or 1}" class="{"big" if abs(v) > 18 else "bar"}"/>'
    for i, v in enumerate([3, -4, 2, 6, -2, 28, 34, -5, 3, -3, 2, -22, 4, -2, 3, 1])) + "</svg>"

_LIST = """<svg viewBox="0 0 220 96" aria-hidden="true">
<rect x="20" y="8" width="120" height="80" rx="8" class="paper"/>
<text x="34" y="32" class="mono">1CRN</text><text x="34" y="52" class="mono">4HHB</text><text x="34" y="72" class="mono">P69905</text>
<rect x="150" y="34" width="52" height="34" rx="6" class="file"/><text x="160" y="56" class="small">.cif</text>
</svg>"""

_RUN = "<svg viewBox=\"0 0 220 96\" aria-hidden=\"true\">" + ''.join(
    f'<g transform="translate({18 + 48 * i},18)"><rect width="38" height="46" rx="6" class="paper"/>'
    f'<polyline points="6,34 13,16 20,28 27,12 33,24" class="mini"/></g>' for i in range(4)) + \
    '<rect x="18" y="76" width="182" height="7" rx="3.5" class="track"/><rect x="18" y="76" width="122" height="7" rx="3.5" class="fill"/></svg>'

_TABLE = "<svg viewBox=\"0 0 220 96\" aria-hidden=\"true\"><rect x=\"14\" y=\"8\" width=\"192\" height=\"80\" rx=\"7\" class=\"paper\"/>" \
         "<rect x=\"14\" y=\"8\" width=\"192\" height=\"18\" rx=\"7\" class=\"hdr\"/>" + ''.join(
    f'<line x1="14" y1="{26 + 15.5 * i}" x2="206" y2="{26 + 15.5 * i}" class="rule"/>' for i in range(1, 4)) + ''.join(
    f'<line x1="{14 + 48 * i}" y1="8" x2="{14 + 48 * i}" y2="88" class="rule"/>' for i in range(1, 4)) + "</svg>"


# --------------------------------------------------------------------------------------------- page graphics
def compare_explainer() -> None:
    _show(_steps("How a comparison works", "Three steps, run on the chain you choose from each structure.", [
        (_PAIR, "Pair the residues", "The two sequences are aligned, so each residue in A is matched with its "
                                     "counterpart in B. Gaps are left unpaired."),
        (_SUPER, "Superpose for the best TM-score", "B is rotated onto A to maximise the TM-score; the distance each "
                                                     "paired Cα moves is its shift."),
        (_DELTA, "Measure Δκ at every residue", "For each paired residue, κ in B minus κ in A. Large values mark the "
                                               "hinges where the backbone bends differently."),
    ]))
    _show("""<section class="pf-info"><div class="pf-info-h">Reading the numbers</div>
<div class="pf-scale"><div class="bar"><i style="left:17%"></i><i style="left:50%"></i></div>
<div class="ticks"><span style="left:0">0</span><span style="left:17%">0.17<br><em>unrelated proteins</em></span>
<span style="left:50%">0.5<br><em>same fold</em></span><span style="left:100%">1<br><em>identical</em></span></div>
<div class="cap">TM-score scale. Pairs of unrelated proteins average about 0.17; above 0.5 two chains share a fold
(Zhang and Skolnick 2004, Xu and Zhang 2010).</div></div>
<div class="pf-notes"><div><b>Cα RMSD</b><span>Average distance between paired Cα atoms after superposition, in Å. It grows with
domain motions even when each domain is unchanged.</span></div>
<div><b>Mean |Δκ|</b><span>How differently the backbone bends on average. Between identical chains in one crystal
the median difference is 1.5–3° per residue, so values well above that mean a real change.</span></div>
<div><b>Sequence identity</b><span>Share of paired residues with the same amino acid. 100% means two states of one
protein.</span></div></div></section>""")


def batch_explainer() -> None:
    _show(_steps("What a batch run gives you", "", [
        (_LIST, "List your structures", "PDB IDs or UniProt accessions, one per line, plus any files you upload. There is no limit; each takes a few seconds."),
        (_RUN, "Each one is analysed in turn", "The same analysis as a single run, with a progress bar; a structure "
                                               "that fails is reported and skipped."),
        (_TABLE, "One row per structure", "Sort and compare in the page, or download the table as CSV or Excel."),
    ]))
    groups = [('Identity', ['Name', 'Structure ID', 'Method', 'Resolution', 'Models', 'Chains', 'Residues']),
              ('Composition', ['Molecular weight', 'pI']),
              ('Fold', ['Helix %', 'Strand %', 'Coil %', 'Rg', 'Rg / expected', 'Surface area']),
              ('Validation', ['Ramachandran favoured %', 'Ramachandran outliers %', 'Chain breaks']),
              ('Cα angles', ['Mean angle', 'Smallest angle', 'Where it is', 'Unusual Cα angles'])]
    cols = ''.join(f'<div class="{"kappa" if g == "Cα angles" else ""}"><b>{esc(g)}</b>'
                   + ''.join(f'<span>{esc(c)}</span>' for c in cs) + '</div>' for g, cs in groups)
    _show(f'<section class="pf-info"><div class="pf-info-h">Columns in the table</div><div class="pf-cols">{cols}</div></section>')


def run_map() -> None:
    stages = [('Cα geometry', 'every κ and τ, ranked against 215,403 residues'),
              ('Backbone', 'DSSP secondary structure, Ramachandran, Cβ deviation'),
              ('Contacts', 'hydrogen bonds, salt bridges, disulfides, aromatic pairs'),
              ('Surfaces', 'solvent exposure, contact maps, chain interfaces'),
              ('Ligands and motion', 'binding sites, pockets, flexibility'),
              ('Shape and sequence', 'size, compactness, composition, pI')]
    items = ''.join(f'<li><i>{i}</i><b>{esc(t)}</b><span>{esc(d)}</span></li>' for i, (t, d) in enumerate(stages, 1))
    _show(f'<section class="pf-info"><div class="pf-info-h">What one run computes</div><ol class="pf-runmap">{items}</ol></section>')


def guide_map() -> None:
    results = ['Overview', '3D viewer', 'Cα angles', 'Backbone', 'Interactions', 'Surfaces and interfaces',
               'Quality and flexibility', 'Ligands and pockets', 'Geometry and distances', 'Sequence', 'Ensemble']
    arrow = '<svg class="arr" viewBox="0 0 28 16" aria-hidden="true"><path d="M2 8h22M18 2l6 6-6 6"/></svg>'
    res = ''.join(f'<span>{esc(r)}</span>' for r in results)
    _show(f"""<section class="pf-info"><div class="pf-info-h">How ProFA is organised</div>
<div class="pf-flow"><div class="box"><b>Start</b><span>Fetch by ID, upload, or open an example</span></div>{arrow}
<div class="box"><b>Set up</b><span>Check the structure and choose the options</span></div>{arrow}
<div class="box wide"><b>Results pages</b><div class="pf-tags">{res}</div></div>{arrow}
<div class="box"><b>Report and export</b><span>PDF report, Excel, ZIP</span></div></div>
<div class="pf-flow side"><div class="box"><b>Compare structures</b><span>Two structures: TM-score, RMSD and Δκ per residue</span></div>
<div class="box"><b>Batch summary</b><span>Any number of structures, one row each</span></div></div></section>""")
