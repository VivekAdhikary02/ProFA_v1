"""ProFA home page: what the tool does, an interactive C-alpha angle explainer and a live 3D demo."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import streamlit as st
import streamlit.components.v1 as components

from profa.analysis.ca_geometry import load_reference

EXAMPLE = Path(__file__).resolve().parents[1] / 'data' / 'examples' / '1CRN.cif.gz'


def _densities():
    """Reference kappa densities (per degree, 60-170) for helix, strand and coil from the bundled quantiles."""
    ref = load_reference()
    edges = np.arange(60, 171, 1.0)
    out = {}
    for key, name in (('ALL|H', 'Helix'), ('ALL|E', 'Strand'), ('ALL|C', 'Coil')):
        q = np.array(ref['kappa_quantiles'][key]['q'])
        cdf = np.interp(edges, q, np.linspace(0, 1, len(q)), left=0, right=1)
        out[name] = {'n': ref['kappa_quantiles'][key]['n'], 'density': np.diff(cdf).round(5).tolist(),
                     'median': float(q[500]), 'p05': float(q[5]), 'p995': float(q[995])}
    return {'edges': edges.tolist(), 'groups': out, 'chains': ref['provenance']['chains_used'],
            'residues': ref['provenance']['residues']}


def angle_explainer(dark: bool):
    data = _densities()
    from profa.ui.design import PALETTES
    p = PALETTES['dark' if dark else 'light']
    bg, fg, grid, muted = p['panel'], p['ink'], p['hair'], p['muted']
    html = """
<style>
@font-face{font-family:'ProFA Sans';font-weight:400;src:url('/app/static/fonts/atkinson-hyperlegible-next-latin-400-normal.woff2') format('woff2');unicode-range:U+0000-00FF,U+0131,U+0152-0153,U+2000-206F,U+2212;}
@font-face{font-family:'ProFA Sans';font-weight:500;src:url('/app/static/fonts/atkinson-hyperlegible-next-latin-500-normal.woff2') format('woff2');unicode-range:U+0000-00FF,U+0131,U+0152-0153,U+2000-206F,U+2212;}
@font-face{font-family:'ProFA Sans';font-weight:600;src:url('/app/static/fonts/atkinson-hyperlegible-next-latin-600-normal.woff2') format('woff2');unicode-range:U+0000-00FF,U+0131,U+0152-0153,U+2000-206F,U+2212;}
@font-face{font-family:'ProFA Sans';font-weight:700;src:url('/app/static/fonts/atkinson-hyperlegible-next-latin-700-normal.woff2') format('woff2');unicode-range:U+0000-00FF,U+0131,U+0152-0153,U+2000-206F,U+2212;}
@font-face{font-family:'ProFA Sans';font-weight:400;src:url('/app/static/fonts/ibm-plex-sans-greek-400-normal.woff2') format('woff2');unicode-range:U+0370-03FF;}
@font-face{font-family:'ProFA Sans';font-weight:600;src:url('/app/static/fonts/ibm-plex-sans-greek-600-normal.woff2') format('woff2');unicode-range:U+0370-03FF;}
@font-face{font-family:'ProFA Sans';font-weight:700;src:url('/app/static/fonts/ibm-plex-sans-greek-600-normal.woff2') format('woff2');unicode-range:U+0370-03FF;}
html,body{margin:0;background:BG;}
#ex{font-family:'ProFA Sans','Segoe UI',system-ui,sans-serif;color:FG;background:BG;display:flex;gap:28px;flex-wrap:wrap;
    align-items:stretch;border:1px solid LINE;border-radius:10px;padding:18px 20px 14px 20px;box-sizing:border-box;}
#ex .h{font-weight:600;font-size:14px;margin-bottom:6px;}
#ex .note{font-size:13px;line-height:1.55;color:MUTED;}
#verdict{font-size:13.5px;line-height:1.6;}
#mol circle:focus{outline:none;}
</style>
<div id="ex">
  <div style="flex:1 1 360px;min-width:320px;">
    <div class="h">Drag the middle Cα atom</div>
    <svg id="mol" viewBox="0 0 360 250" style="width:100%;max-width:420px;height:auto;touch-action:none;user-select:none;">
      <defs><radialGradient id="ca" cx="35%" cy="35%"><stop offset="0%" stop-color="ATOMLIGHT"/><stop offset="100%" stop-color="COBALT"/></radialGradient>
            <radialGradient id="cac" cx="35%" cy="35%"><stop offset="0%" stop-color="ROSELIGHT"/><stop offset="100%" stop-color="ROSE"/></radialGradient></defs>
      <path id="arc" fill="ROSEFILL" stroke="ROSE" stroke-width="1.5"/>
      <line id="b1" stroke="GRID2" stroke-width="7" stroke-linecap="round"/><line id="b2" stroke="GRID2" stroke-width="7" stroke-linecap="round"/>
      <circle id="a" r="17" fill="url(#ca)"/><circle id="c" r="17" fill="url(#ca)"/>
      <circle id="b" r="19" fill="url(#cac)" style="cursor:grab"/>
      <text id="ta" font-size="12" fill="FG">CA(i−1)</text><text id="tc" font-size="12" fill="FG">CA(i+1)</text><text id="tb" font-size="12" fill="FG" font-weight="700">CA(i)</text>
      <text id="kl" font-size="15" fill="ROSE" font-weight="600"></text>
    </svg>
    <div class="note">κ is the angle at CA(i) between its two neighbouring Cα atoms, each about 3.8 Å away.
      It summarises the local backbone shape in one number: tight in helices, open in strands.</div>
  </div>
  <div style="flex:1.4 1 420px;min-width:340px;">
    <div class="h">Where this κ falls in real proteins</div>
    <svg id="hist" viewBox="0 0 520 300" style="width:100%;height:auto;"></svg>
    <div id="verdict" style="font-size:13px;line-height:1.55;min-height:62px;"></div>
  </div>
</div>
<script>
const D = DATA;
const S = (id) => document.getElementById(id);
const cols = {Helix:'#D4703A', Strand:'#2E86AB', Coil:'#8D99AE'};
const A = {x:70, y:175}, C = {x:290, y:175}; let B = {x:180, y:95};
function kappa(){ const v1=[A.x-B.x,A.y-B.y], v2=[C.x-B.x,C.y-B.y]; const c=(v1[0]*v2[0]+v1[1]*v2[1])/Math.hypot(...v1)/Math.hypot(...v2); return Math.acos(Math.max(-1,Math.min(1,c)))*180/Math.PI; }
function pct(name,k){ const g=D.groups[name]; let s=0; for(let i=0;i<g.density.length;i++){ if(D.edges[i+1]<=k) s+=g.density[i]; else { s+=g.density[i]*Math.max(0,(k-D.edges[i])); break; } } return 100*s; }
// histogram
const H = S('hist'), W=520, Ht=300, L=46, R=12, T=14, Bm=40;
const x = k => L + (k-60)/(170-60)*(W-L-R);
let ymax = 0; for (const g of Object.values(D.groups)) ymax = Math.max(ymax, ...g.density);
const y = v => T + 12 + (1 - v/ymax)*(Ht-T-Bm-12);
let svg = '';
for (let k=60;k<=170;k+=10){ svg += `<line x1="${x(k)}" x2="${x(k)}" y1="${T}" y2="${Ht-Bm}" stroke="GRID" />`; svg += `<text x="${x(k)}" y="${Ht-Bm+16}" font-size="11" text-anchor="middle" fill="FG">${k}°</text>`; }
for (const [name,g] of Object.entries(D.groups)) {
  let p = `M ${x(60)} ${y(0)} `; g.density.forEach((v,i)=>{ p += `L ${x(D.edges[i]+0.5)} ${y(v)} `; }); p += `L ${x(170)} ${y(0)} Z`;
  svg += `<path d="${p}" fill="${cols[name]}" fill-opacity="0.22" stroke="${cols[name]}" stroke-width="1.6"/>`;
  svg += `<text x="${x(g.median)}" y="${y(Math.max(...g.density))-6}" font-size="12" font-weight="700" text-anchor="middle" fill="${cols[name]}">${name}</text>`;
}
svg += `<text x="${(L+W-R)/2}" y="${Ht-6}" font-size="12" text-anchor="middle" fill="FG">κ, Cα virtual bond angle</text>`;
svg += `<line id="mk" y1="${T}" y2="${Ht-Bm}" stroke="ROSE" stroke-width="2.5" stroke-dasharray="5 3"/>`;
H.innerHTML = svg;
function draw(){
  const k = kappa();
  S('a').setAttribute('cx',A.x); S('a').setAttribute('cy',A.y); S('c').setAttribute('cx',C.x); S('c').setAttribute('cy',C.y);
  S('b').setAttribute('cx',B.x); S('b').setAttribute('cy',B.y);
  for (const [id,P] of [['b1',A],['b2',C]]) { const l=S(id); l.setAttribute('x1',B.x); l.setAttribute('y1',B.y); l.setAttribute('x2',P.x); l.setAttribute('y2',P.y); }
  const r=42, a1=Math.atan2(A.y-B.y,A.x-B.x), a2=Math.atan2(C.y-B.y,C.x-B.x);
  let d=a2-a1; while(d>Math.PI) d-=2*Math.PI; while(d<-Math.PI) d+=2*Math.PI;
  const p1=[B.x+r*Math.cos(a1),B.y+r*Math.sin(a1)], p2=[B.x+r*Math.cos(a1+d),B.y+r*Math.sin(a1+d)];
  S('arc').setAttribute('d',`M ${B.x} ${B.y} L ${p1[0]} ${p1[1]} A ${r} ${r} 0 0 ${d>0?1:0} ${p2[0]} ${p2[1]} Z`);
  const mid=a1+d/2; S('kl').setAttribute('x',B.x+70*Math.cos(mid)-24); S('kl').setAttribute('y',B.y+70*Math.sin(mid)+5); S('kl').textContent=`κ = ${k.toFixed(1)}°`;
  S('ta').setAttribute('x',A.x-28); S('ta').setAttribute('y',A.y+36); S('tc').setAttribute('x',C.x-28); S('tc').setAttribute('y',C.y+36);
  S('tb').setAttribute('x',B.x-20); S('tb').setAttribute('y',B.y-27);
  const kk=Math.max(60,Math.min(170,k)); S('mk').setAttribute('x1',x(kk)); S('mk').setAttribute('x2',x(kk));
  const lines = Object.entries(D.groups).map(([n,g])=>{ const p=pct(n,k); const tag = p<0.5?' <b style="color:ROSE">unusually compressed</b>':(p>99.5?' <b style="color:ROSE">unusually extended</b>':''); return `<span style="color:${cols[n]};font-weight:700">${n}</span>: ${p.toFixed(1)}th percentile${tag}`; });
  S('verdict').innerHTML = `κ = <b>${k.toFixed(1)}°</b>. ` + lines.join(' · ') + `<br><span style="color:MUTED">Reference: ${D.residues.toLocaleString()} residues from ${D.chains.toLocaleString()} MolProbity Top8000 chains (Williams et al. 2018). ProFA flags angles below the 0.5th or above the 99.5th percentile for the residue type and secondary structure.</span>`;
}
let drag=false; const svgm=S('mol');
function pt(e){ const r=svgm.getBoundingClientRect(); const t=e.touches?e.touches[0]:e; return {x:(t.clientX-r.left)*360/r.width, y:(t.clientY-r.top)*250/r.height}; }
S('b').addEventListener('pointerdown',e=>{drag=true; S('b').setPointerCapture(e.pointerId);});
svgm.addEventListener('pointermove',e=>{ if(!drag) return; const p=pt(e); B={x:Math.max(25,Math.min(335,p.x)), y:Math.max(30,Math.min(235,p.y))}; draw(); });
svgm.addEventListener('pointerup',()=>drag=false);
// gentle intro animation: sweep from helix-like to strand-like
let t0=null; function intro(ts){ if(drag) return; if(!t0) t0=ts; const u=Math.min(1,(ts-t0)/2600); const ang=(91+ (123-91)*(0.5-0.5*Math.cos(Math.PI*u))); const h=110/Math.tan(ang*Math.PI/360); B={x:180,y:175-h}; draw(); if(u<1) requestAnimationFrame(intro); }
draw(); requestAnimationFrame(intro);
// grow the frame to fit when the two panels stack on narrow screens
function fit(){ try { const f = window.frameElement, ex = document.getElementById('ex'); if (!f || !ex) return;
  const h = Math.ceil(ex.getBoundingClientRect().height) + 4; f.style.height = h + 'px'; f.setAttribute('height', h);
  const box = f.closest('[data-testid="stElementContainer"]'); if (box) { box.style.height = h + 'px'; box.style.minHeight = h + 'px'; } } catch (e) {} }
if (window.ResizeObserver) new ResizeObserver(fit).observe(document.getElementById('ex')); fit(); window.addEventListener('load', fit);
</script>"""
    import re
    light = lambda c: c  # gradients use the same hue with transparency below
    subs = {'DATA': json.dumps(data), 'ATOMLIGHT': p['cobalt'] + '99', 'COBALT': p['cobalt'], 'ROSELIGHT': p['rose'] + '99',
            'ROSEFILL': p['rose'] + '2E', 'ROSE': p['rose'], 'GRID2': p['muted'], 'GRID': grid, 'LINE': p['line'],
            'MUTED': muted, 'FG': fg, 'BG': bg}
    html = re.sub('|'.join(sorted(subs, key=len, reverse=True)), lambda m: subs[m.group(0)], html)
    components.html(html, height=470)


@st.cache_data(show_spinner=False)
def _demo():
    from profa.analysis.pipeline import structure_analyses
    from profa.core.structure_data import build_pdb_data
    from profa.io.loader import load_structure
    loaded = load_structure(EXAMPLE.read_bytes(), EXAMPLE.name, 'example')
    res = structure_analyses(loaded, build_pdb_data(loaded), 0, extended=False)
    return loaded.text, loaded.fmt, res


def live_demo(dark: bool):
    from profa.ui.design import PALETTES
    from profa.ui.scene import build_scene
    from profa.ui.viewer import mol_viewer
    from profa.ui.workspace_viewer import residue_list
    text, fmt, res = _demo()
    doc, leg = build_scene(fmt, 0, residue_list(res), res, representation='cartoon', scheme='kappa_percentile',
                           label_smallest=3, background=PALETTES['dark' if dark else 'light']['panel'])
    mol_viewer(text, doc, height=430, dark=dark, file_name='1CRN_profa', key='home_demo', auto_spin=True)
    st.caption("Crambin, 46 residues. Blue backbone bends tighter than usual for its residue and fold, red bends wider; "
               "the three tightest angles are drawn on the atoms. Drag to turn it.")


CAPABILITIES = [
    ('Where does the backbone bend oddly?', 'Every <span class="k">κ</span> and τ, ranked by residue type and secondary structure; the ten tightest angles; flags on the ones high-quality proteins rarely show.'),
    ('What does it look like?', 'Mol* in your browser: seven representations, fifteen colourings and the angles themselves drawn as labelled arcs on the atoms.'),
    ('Can I trust this model?', 'DSSP secondary structure, Ramachandran verdicts that match MolProbity, Cβ deviation, cis peptides, B-factors or AlphaFold confidence.'),
    ('What holds it together?', 'Hydrogen bonds, salt bridges, disulfides, aromatic stacks, cation–π pairs and hydrophobic clusters.'),
    ('What touches what?', 'Solvent exposure, contact maps, contact order and the surface buried where chains meet.'),
    ('Where could a drug bind?', 'Each ligand’s contacts and how buried it is, plus pockets found from the shape of the protein.'),
    ('Which parts move?', 'Elastic network models find the flexible loops, the hinges and the slowest collective motions.'),
    ('What changed between two states?', 'TM-score superposition with the change in κ at every residue, and RMSF across NMR models.'),
    ('How do I write it up?', 'A PDF report that explains each result as it shows it, an Excel workbook of every table, and a ZIP of everything.'),
]


def capabilities():
    st.markdown('<div class="pf-capabilities">' + ''.join(f'<div><div class="t">{t}</div><p>{d}</p></div>' for t, d in CAPABILITIES)
                + '</div>', unsafe_allow_html=True)
