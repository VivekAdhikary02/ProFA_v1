"""
Home-page hero: the twenty amino acids drift and turn in 3D (heavy atoms, ball and stick, C-alpha
ringed in rose because it is the vertex of kappa). Hover pauses one; click opens its card with a fact
and its numbers in ProFA's reference set. Motion stops when the reader prefers reduced motion.
"""

from __future__ import annotations

import json
from pathlib import Path

import streamlit.components.v1 as components

from profa.ui.design import PALETTES

DATA = Path(__file__).resolve().parents[1] / 'data' / 'amino_acids.json'

TEMPLATE = r"""
<style>
@font-face{font-family:'ProFA Sans';font-weight:400;src:url('/app/static/fonts/atkinson-hyperlegible-next-latin-400-normal.woff2') format('woff2');unicode-range:U+0000-00FF,U+0131,U+0152-0153,U+2000-206F,U+2212;}
@font-face{font-family:'ProFA Sans';font-weight:500;src:url('/app/static/fonts/atkinson-hyperlegible-next-latin-500-normal.woff2') format('woff2');unicode-range:U+0000-00FF,U+0131,U+0152-0153,U+2000-206F,U+2212;}
@font-face{font-family:'ProFA Sans';font-weight:600;src:url('/app/static/fonts/atkinson-hyperlegible-next-latin-600-normal.woff2') format('woff2');unicode-range:U+0000-00FF,U+0131,U+0152-0153,U+2000-206F,U+2212;}
@font-face{font-family:'ProFA Sans';font-weight:700;src:url('/app/static/fonts/atkinson-hyperlegible-next-latin-700-normal.woff2') format('woff2');unicode-range:U+0000-00FF,U+0131,U+0152-0153,U+2000-206F,U+2212;}
@font-face{font-family:'ProFA Sans';font-weight:400;src:url('/app/static/fonts/ibm-plex-sans-greek-400-normal.woff2') format('woff2');unicode-range:U+0370-03FF;}
@font-face{font-family:'ProFA Sans';font-weight:600;src:url('/app/static/fonts/ibm-plex-sans-greek-600-normal.woff2') format('woff2');unicode-range:U+0370-03FF;}
@font-face{font-family:'ProFA Sans';font-weight:700;src:url('/app/static/fonts/ibm-plex-sans-greek-600-normal.woff2') format('woff2');unicode-range:U+0370-03FF;}
*{box-sizing:border-box}
html,body{margin:0;height:100%;background:transparent;overflow:hidden;font-family:'ProFA Sans','Segoe UI',system-ui,sans-serif;color:%INK%}
#hero{position:relative;height:100%;border-radius:16px;overflow:hidden;border:1px solid %LINE%;
      background:radial-gradient(circle at 1px 1px, %DOT% 1px, transparent 1.3px) 0 0/22px 22px, %PANEL%;}
canvas{position:absolute;inset:0;width:100%;height:100%;cursor:default}
#copy{position:absolute;left:0;top:0;bottom:0;width:54%;padding:40px 42px;pointer-events:none;
      background:linear-gradient(90deg, %PANEL% 80%, %PANELT% 100%);}
#copy h1{font-size:42px;line-height:1.08;letter-spacing:-0.02em;font-weight:700;margin:0 0 16px 0;max-width:17ch}
#copy h1 .k{color:%ROSE%}
#copy p{font-size:18px;line-height:1.55;color:%MUTED%;margin:0 0 22px 0;max-width:44ch}
.pills{display:flex;flex-wrap:wrap;gap:8px}
.pill{font-size:14.5px;padding:5px 11px;border-radius:999px;border:1px solid %LINE%;background:%PANEL%;color:%INK%}
.pill b{font-weight:600}
#hint{font-size:15px;color:%COBALT%;margin-top:18px;transition:opacity .4s}
#card{position:absolute;right:18px;top:18px;width:min(420px,46%);background:%PANEL%;border:1px solid %LINE%;border-radius:14px;
      padding:18px 20px 16px 20px;box-shadow:0 18px 40px -18px rgba(10,20,40,.35);transform:translateY(10px) scale(.98);opacity:0;
      pointer-events:none;transition:opacity .25s ease, transform .25s ease}
#card.on{opacity:1;transform:none;pointer-events:auto}
#card .top{display:flex;align-items:baseline;gap:10px;margin-bottom:2px}
#card .nm{font-size:24px;font-weight:600;letter-spacing:-0.01em}
#card .codes{font-size:14.5px;color:%MUTED%}
#card .cls{font-size:14px;color:%COBALT%;margin-bottom:10px}
#card .fact{font-size:16px;line-height:1.55;margin:0 0 14px 0}
#card .nums{display:grid;grid-template-columns:repeat(3,1fr);border-top:1px solid %LINE%;padding-top:10px;gap:8px;text-align:center}
#card .nums span{display:block;font-size:13px;color:%MUTED%}
#card .nums b{font-size:17px;font-weight:600}
#card .nums .kap b{color:%ROSE%}
#card .bar{display:flex;height:8px;border-radius:4px;overflow:hidden;margin:12px 0 4px 0}
#card .legend{font-size:13px;color:%MUTED%;display:flex;gap:12px}
#card .legend i{display:inline-block;width:8px;height:8px;border-radius:2px;margin-right:4px}
#card .src{font-size:12.5px;color:%MUTED%;margin-top:9px}
#card button{position:absolute;top:10px;right:10px;border:0;background:transparent;color:%MUTED%;font-size:20px;cursor:pointer;
             width:30px;height:30px;border-radius:8px}
#card button:hover{background:%SUNK%;color:%INK%}
#card .nav{display:flex;gap:8px;margin-top:12px}
#card .nav a{font-size:14.5px;color:%COBALT%;cursor:pointer;text-decoration:none;border:1px solid %LINE%;border-radius:8px;padding:4px 10px}
#card .nav a:hover{border-color:%COBALT%}
@media (max-width:760px){#copy{width:100%;bottom:auto;padding:26px 26px 10px 26px;background:%PANEL%}#copy p{margin-bottom:16px}#hint{margin-top:12px}
  #copy h1{font-size:32px}#card{width:calc(100% - 36px)}}
</style>
<div id="hero">
  <canvas id="cv"></canvas>
  <div id="copy">
    <h1>Proteins bend at every residue. ProFA measures every bend.</h1>
    <p>Load any structure to see each Cα angle ranked against 215,403 residues from the best-determined proteins,
       with the folds, contacts, pockets and motions around it.</p>
    <div class="pills"><span class="pill"><b>215,403</b> reference residues</span><span class="pill"><b>15</b> ways to colour in 3D</span>
      <span class="pill"><b>PDF</b> reports</span></div>
    <div id="hint">All twenty amino acids are on the right, with the Cα ringed in rose. Click one to meet it.</div>
  </div>
  <div id="card" role="dialog" aria-live="polite"><button id="x" aria-label="Close">×</button><div id="cb"></div></div>
</div>
<script>
const AA = %DATA%;
const COL = {C:'%CCOL%', N:'%NCOL%', O:'%OCOL%', S:'%SCOL%'};
const RAD = {C:0.70, N:0.66, O:0.64, S:0.95};
const SS = {helix:'#D4703A', strand:'#2E86AB', coil:'#A3ACB9'};
const reduce = window.matchMedia('(prefers-reduced-motion: reduce)').matches;
const cv = document.getElementById('cv'), ctx = cv.getContext('2d');
let W = 0, H = 0, dpr = Math.min(2, window.devicePixelRatio || 1);
function size(){ const r = cv.getBoundingClientRect(); W = r.width; H = r.height; cv.width = W*dpr; cv.height = H*dpr; ctx.setTransform(dpr,0,0,dpr,0,0); }
function hintText(){ const h = document.getElementById('hint');
  if (h) h.textContent = 'All twenty amino acids are ' + (W > 760 ? 'on the right' : 'below') + ', with the Cα ringed in rose. Click one to meet it.'; }
size(); hintText(); window.addEventListener('resize', () => { size(); hintText(); });
// centre each molecule and give it a home cell to bob around, so the field never clumps
function rnd(a,b){ return a + Math.random()*(b-a); }
const mols = AA.map((m, i) => {
  const c = [0,1,2].map(k => m.atoms.reduce((s,a)=>s+a[k+1],0)/m.atoms.length);
  const pts = m.atoms.map(a => [a[1]-c[0], a[2]-c[1], a[3]-c[2]]);
  const ext = Math.max(...pts.map(p => Math.hypot(...p)));
  return {m, pts, ext, i, ph: rnd(0, 6.28), fx: rnd(.18,.32), fy: rnd(.22,.4), ax: rnd(0,6.28), ay: rnd(0,6.28),
          sx: rnd(.12,.3)*(Math.random()<.5?-1:1), sy: rnd(.18,.4)*(Math.random()<.5?-1:1), scale: 1, hover: false};
});
let t = 0;
function layout(){
  const wide = W > 760, cols = wide ? 4 : 7, rows = wide ? 5 : 3;
  const copyH = document.getElementById('copy').offsetHeight;
  const x0 = wide ? 0.555 : 0.02, x1 = 0.985, y0 = wide ? 0.02 : Math.min(0.7, (copyH + 6) / H), y1 = 0.955;
  const cw = (x1-x0)*W/cols, ch = (y1-y0)*H/rows;
  return {cols, x0, y0, cw, ch, unit: Math.min(cw, ch) / 7.6};
}
let hovered = null, selected = null, last = performance.now();
function rot(p, ax, ay){ const [x,y,z]=p; const cy=Math.cos(ay), sy=Math.sin(ay); let x1=x*cy+z*sy, z1=-x*sy+z*cy;
  const cx=Math.cos(ax), sx=Math.sin(ax); return [x1, y*cx - z1*sx, y*sx + z1*cx]; }
function frame(now){
  const dt = Math.min(0.05, (now-last)/1000); last = now;
  ctx.clearRect(0,0,W,H);
  if (!reduce) t += dt;
  const L = layout(), unit = L.unit;
  for (const o of mols){
    const still = o.hover || o === selected;
    if (!reduce && !still){ o.ax += o.sx*dt; o.ay += o.sy*dt; o.tt = (o.tt || 0) + dt; }
    const col = o.i % L.cols, row = Math.floor(o.i / L.cols), tt = o.tt || 0;
    const cxh = L.x0*W + (col + 0.5 + (row % 2 ? 0.18 : -0.18))*L.cw + (reduce ? 0 : Math.sin(tt*o.fx + o.ph)*L.cw*0.1);
    const cyh = L.y0*H + (row + 0.5)*L.ch - 8 + (reduce ? 0 : Math.sin(tt*o.fy + o.ph*1.7)*L.ch*0.1);
    const target = (o.hover || o === selected) ? 1.35 : 1; o.scale += (target - o.scale)*Math.min(1, dt*10);
    const cx = cxh, cy = cyh, s = unit*o.scale*(o.ext > 4.8 ? 4.8/o.ext : 1);
    const P = o.pts.map(p => rot(p, o.ax, o.ay));
    const half = Math.min(o.ext*s, L.cw*0.55);
    o.box = [cx - half, cy - half, cx + half, cy + half + 16];
    ctx.globalAlpha = (selected && o !== selected) ? 0.3 : 1;
    // bonds, back to front
    const bonds = o.m.bonds.map(b => [b, (P[b[0]][2]+P[b[1]][2])/2]).sort((a,b)=>a[1]-b[1]);
    const atoms = P.map((p,i)=>[i,p[2]]).sort((a,b)=>a[1]-b[1]);
    ctx.lineCap = 'round';
    for (const [b] of bonds){
      const p = P[b[0]], q = P[b[1]];
      ctx.strokeStyle = '%BOND%'; ctx.lineWidth = Math.max(1.6, s*0.18);
      ctx.beginPath(); ctx.moveTo(cx+p[0]*s, cy+p[1]*s); ctx.lineTo(cx+q[0]*s, cy+q[1]*s); ctx.stroke();
    }
    for (const [i] of atoms){
      const el = o.m.atoms[i][0], p = P[i], r = s*RAD[el]*0.62*(1 + p[2]*0.025);
      const g = ctx.createRadialGradient(cx+p[0]*s - r*0.35, cy+p[1]*s - r*0.35, r*0.1, cx+p[0]*s, cy+p[1]*s, r);
      g.addColorStop(0, '#ffffff'); g.addColorStop(0.35, COL[el]); g.addColorStop(1, COL[el]);
      ctx.fillStyle = g; ctx.beginPath(); ctx.arc(cx+p[0]*s, cy+p[1]*s, r, 0, 6.2832); ctx.fill();
      if (i === o.m.ca){ ctx.strokeStyle = '%ROSE%'; ctx.lineWidth = 2; ctx.beginPath(); ctx.arc(cx+p[0]*s, cy+p[1]*s, r+3.5, 0, 6.2832); ctx.stroke(); }
    }
    ctx.fillStyle = (o.hover || o === selected) ? '%INK%' : '%MUTED%';
    ctx.font = ((o.hover || o === selected) ? '600 ' : '500 ') + '14px "ProFA Sans", sans-serif'; ctx.textAlign = 'center';
    ctx.fillText(o.m.code[0] + o.m.code.slice(1).toLowerCase(), cx, cy + half + 12);
    ctx.globalAlpha = 1;
  }
  requestAnimationFrame(frame);
}
requestAnimationFrame(frame);
function pick(e){ const r = cv.getBoundingClientRect(), x = e.clientX - r.left, y = e.clientY - r.top;
  let best = null, bd = 1e9;
  for (const o of mols){ if (!o.box) continue; const [a,b,c,d] = o.box;
    if (x>=a && x<=c && y>=b && y<=d){ const dd = Math.hypot(x-(a+c)/2, y-(b+d)/2); if (dd < bd){ bd = dd; best = o; } } }
  return best; }
cv.addEventListener('mousemove', e => { const o = pick(e); if (hovered && hovered !== o) hovered.hover = false;
  hovered = o; if (o) o.hover = true; cv.style.cursor = o ? 'pointer' : 'default'; });
cv.addEventListener('mouseleave', () => { if (hovered) hovered.hover = false; hovered = null; });
cv.addEventListener('click', e => { const o = pick(e); if (o) show(o); });
function show(o){
  selected = o; const m = o.m; document.getElementById('hint').style.opacity = 0;
  document.getElementById('cb').innerHTML = `
    <div class="top"><span class="nm">${m.name}</span><span class="codes">${m.code[0]+m.code.slice(1).toLowerCase()} (${m.one})</span></div>
    <div class="cls">${m.cls}</div>
    <p class="fact">${m.fact}</p>
    <div class="nums"><div><span>Share of residues</span><b>${m.share}%</b></div>
      <div class="kap"><span>Median κ</span><b>${m.median_kappa}°</b></div><div><span>Rank by abundance</span><b>${m.rank} of 20</b></div></div>
    <div class="bar"><div style="width:${m.helix}%;background:${SS.helix}"></div><div style="width:${m.strand}%;background:${SS.strand}"></div><div style="width:${m.coil}%;background:${SS.coil}"></div></div>
    <div class="legend"><span><i style="background:${SS.helix}"></i>Helix ${m.helix}%</span><span><i style="background:${SS.strand}"></i>Strand ${m.strand}%</span><span><i style="background:${SS.coil}"></i>Coil ${m.coil}%</span></div>
    <div class="src">Numbers from ${m.n.toLocaleString()} ${m.name.toLowerCase()} residues in ProFA's Top8000 reference set.</div>
    <div class="nav"><a id="prev">Previous</a><a id="next">Next</a></div>`;
  document.getElementById('card').classList.add('on');
  const i = mols.indexOf(o);
  document.getElementById('prev').onclick = () => show(mols[(i+19)%20]);
  document.getElementById('next').onclick = () => show(mols[(i+1)%20]);
}
document.getElementById('x').onclick = () => { selected = null; document.getElementById('card').classList.remove('on'); };
</script>
"""


def render(dark: bool, height: int = 600):
    p = PALETTES['dark' if dark else 'light']
    data = json.loads(DATA.read_text(encoding='utf-8'))
    order = sorted(data, key=lambda d: -d['share'])
    for d in data:
        d['rank'] = order.index(d) + 1
    subs = {
        '%DATA%': json.dumps(data, ensure_ascii=False), '%INK%': p['ink'], '%MUTED%': p['muted'], '%LINE%': p['line'],
        '%PANEL%': p['panel'], '%PANELT%': p['panel'] + '00', '%SUNK%': p['sunk'], '%ROSE%': p['rose'], '%COBALT%': p['cobalt'],
        '%DOT%': '#2A374F' if dark else '#DCE2EA', '%BOND%': '#56627A' if dark else '#9AA4B5',
        '%CCOL%': '#8C97AB' if dark else '#56627A', '%NCOL%': p['cobalt'], '%OCOL%': '#E0533D', '%SCOL%': '#D9A404',
    }
    html = TEMPLATE
    for k, v in subs.items():
        html = html.replace(k, v)
    components.html(html, height=height)
