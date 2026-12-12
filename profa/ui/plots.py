"""
Interactive Plotly figures. Colours follow the app's light or dark palette and keep one meaning everywhere:
rose for the Cα virtual angle κ, cobalt for the main series, orange/blue/grey for helix/strand/coil, teal for a
second comparison series. Every axis carries its quantity and unit; each figure is drawn beside a short
"How to read this" note in the page.
"""

from __future__ import annotations

from typing import Any, Dict

import numpy as np
import plotly.graph_objects as go
from plotly.subplots import make_subplots

from profa.analysis.ramachandran import CLASS_LABELS, load_grids, FAVOURED, ALLOWED

SS_COLOURS = {'H': '#D4703A', 'E': '#2e86ab', 'C': '#A3ACB9'}
FLAG_COLOURS = {'compressed': '#6B4FBB', 'extended': '#D98E04', 'rare angle-torsion pair': '#12867A'}
FONT = dict(family="ProFA Sans, 'Segoe UI', system-ui, sans-serif", size=14.5)
_STATE = {'dark': False}


def _register_templates():
    import plotly.graph_objects as _go
    import plotly.io as pio
    for name, p in (('profa_light', dict(ink='#141C2E', muted='#4A5468', grid='#E6EAF0', line='#C9D1DC', panel='#FFFFFF',
                                          colorway=['#2350C7', '#C8325E', '#12867A', '#D98E04', '#6B4FBB', '#5A6478'])),
                    ('profa_dark', dict(ink='#E8ECF4', muted='#AEB8C9', grid='#26324A', line='#3A4762', panel='#151E2E',
                                         colorway=['#7A98F7', '#F06A93', '#3CC4B2', '#F2B33D', '#A58BF0', '#94A0B4']))):
        axis = dict(gridcolor=p['grid'], linecolor=p['line'], zerolinecolor=p['line'], tickcolor=p['line'],
                    title=dict(font=dict(color=p['muted'])), tickfont=dict(color=p['muted']), showline=True, ticks='outside')
        t = _go.layout.Template(layout=dict(
            font=dict(family=FONT['family'], size=FONT['size'], color=p['ink']), colorway=p['colorway'],
            paper_bgcolor=p['panel'], plot_bgcolor=p['panel'], xaxis={**axis, 'showgrid': False}, yaxis=axis,
            legend=dict(bgcolor='rgba(0,0,0,0)', font=dict(color=p['ink'])),
            hoverlabel=dict(font=dict(family=FONT['family'], size=14)), title=dict(font=dict(color=p['ink'], size=16)),
            margin=dict(l=60, r=24, t=36, b=44)))
        pio.templates[name] = t


_register_templates()


def show(fig, **kwargs):
    """Draw a figure in ProFA's light or dark template (not Streamlit's fixed chart theme)."""
    import streamlit as st
    fig.update_layout(template=_tpl(), font=FONT)
    fig.update_xaxes(automargin=True, title_standoff=12)     # room for rotated tick labels below the axis title
    fig.update_yaxes(automargin=True, title_standoff=8)
    return st.plotly_chart(fig, theme=None, **kwargs)


def set_dark(dark: bool) -> None:
    """Plots follow the app's light or dark mode (reports always use light)."""
    _STATE['dark'] = bool(dark)


def _p() -> dict:
    from profa.ui.design import PALETTES
    return PALETTES['dark' if _STATE['dark'] else 'light']


def _note(fig, text: str) -> None:
    """A one-line subtitle under the title, in the muted colour."""
    fig.add_annotation(text=text, xref='paper', yref='paper', x=0, y=1.0, yanchor='bottom', xanchor='left',
                       showarrow=False, font=dict(size=13, color=_p()['muted']))


def _tpl() -> str:
    return 'profa_dark' if _STATE['dark'] else 'profa_light'


def angle_profile(ca: Dict[str, Any], chain_id: str) -> go.Figure:
    """kappa along the chain with the reference 0.5-99.5 % band and a secondary-structure track."""
    rows = [r for r in ca['rows'] if r['chain_id'] == chain_id]
    x = [r['residue_id'] for r in rows]
    fig = make_subplots(rows=2, cols=1, shared_xaxes=True, row_heights=[0.88, 0.12], vertical_spacing=0.02)
    fig.add_trace(go.Scatter(x=x, y=[r['kappa'] for r in rows], mode='lines+markers', name='κ',
                             line=dict(color=_p()['rose'], width=1.4), marker=dict(size=4, color=_p()['rose']),
                             customdata=[[r['residue_name'], r.get('ss3') or '', r.get('kappa_percentile', np.nan)] for r in rows],
                             hovertemplate='%{customdata[0]} %{x}<br>κ = %{y:.2f}°<br>SS: %{customdata[1]}'
                                           '<br>percentile %{customdata[2]:.2f}<extra></extra>'), row=1, col=1)
    for flag, colour in FLAG_COLOURS.items():
        sel = [r for r in rows if r.get('flag') == flag]
        if sel:
            fig.add_trace(go.Scatter(x=[r['residue_id'] for r in sel], y=[r['kappa'] for r in sel], mode='markers',
                                     name=flag.capitalize(), marker=dict(size=10, color=colour, symbol='diamond',
                                                                         line=dict(width=1, color=_p()['ink'])),
                                     hovertemplate='%{x}: κ = %{y:.2f}°<extra>' + flag + '</extra>'), row=1, col=1)
    fig.add_trace(go.Bar(x=x, y=[1] * len(rows), marker_color=[SS_COLOURS.get(r.get('ss3') or 'C') for r in rows],
                         showlegend=False, hovertext=[f"{r['residue_id']}: {r.get('ss3')}" for r in rows],
                         hoverinfo='text'), row=2, col=1)
    fig.update_yaxes(title_text='κ, Cα virtual bond angle (°)', row=1, col=1)
    fig.update_yaxes(visible=False, row=2, col=1)
    fig.update_xaxes(title_text=f'Residue number, chain {chain_id} (bar: secondary structure)', type='category', row=2, col=1)
    fig.update_layout(height=430, bargap=0, font=FONT, margin=dict(l=60, r=20, t=30, b=40),
                      legend=dict(orientation='h', y=1.08), template=_tpl())
    return fig


def kappa_tau_map(ca: Dict[str, Any], reference: Dict[str, Any] | None) -> go.Figure:
    fig = go.Figure()
    if reference:
        g = reference['kappa_tau']
        k = g['kappa_min'] + g['kappa_step'] * (np.arange(g['kappa_bins']) + 0.5)
        t = g['tau_min'] + g['tau_step'] * (np.arange(g['tau_bins']) + 0.5)
        pct = np.array(g['pct']['ALL'])
        band = np.digitize(pct, [0.5, 10.0, 50.0]).astype(float)     # 0 rare, 1 outer 99.5%, 2 core 90%, 3 core 50%
        band[band == 0] = np.nan
        fig.add_trace(go.Heatmap(x=t, y=k, z=band, zmin=1, zmax=3, showscale=False, hoverinfo='skip',
                                 colorscale=([[0, '#1B2638'], [0.33, '#1B2638'], [0.34, '#24385A'], [0.66, '#24385A'],
                                              [0.67, '#2F4E80'], [1, '#2F4E80']] if _STATE['dark'] else
                                             [[0, '#eef4fa'], [0.33, '#eef4fa'], [0.34, '#c6dcef'], [0.66, '#c6dcef'],
                                              [0.67, '#8fb8dd'], [1, '#8fb8dd']])))
    rows = [r for r in ca['rows'] if r['tau'] is not None]
    fig.add_trace(go.Scatter(x=[r['tau'] for r in rows], y=[r['kappa'] for r in rows], mode='markers',
                             marker=dict(size=6, color=[SS_COLOURS.get(r.get('ss3') or 'C') for r in rows],
                                         line=dict(width=0.5, color=_p()['ink'])),
                             text=[f"{r['chain_id']} {r['residue_name']} {r['residue_id']}" for r in rows],
                             hovertemplate='%{text}<br>τ = %{x:.1f}°<br>κ = %{y:.1f}°<extra></extra>', name='Residues'))
    fig.update_layout(xaxis=dict(title='τ, Cα virtual torsion (°)', range=[-180, 180], dtick=60, showgrid=True),
                      yaxis=dict(title='κ, Cα virtual bond angle (°)', range=[60, 170]),
                      height=480, font=FONT, template=_tpl(), showlegend=False,
                      margin=dict(l=60, r=20, t=30, b=50))
    return fig


def ramachandran_plot(rama: Dict[str, Any], rama_class: str) -> go.Figure:
    grid = load_grids()[rama_class]
    centres = -179 + 2 * np.arange(180)
    fig = go.Figure(go.Contour(x=centres, y=centres, z=grid.T, showscale=False, hoverinfo='skip',
                               contours=dict(coloring='fill', start=ALLOWED[rama_class], end=FAVOURED,
                                             size=FAVOURED - ALLOWED[rama_class]),
                               colorscale=([[0, 'rgba(0,0,0,0)'], [0.001, '#3A2E24'], [1, '#8A5A2E']] if _STATE['dark'] else
                                           [[0, 'rgba(255,255,255,0)'], [0.001, '#fde8cf'], [1, '#f6b26b']]),
                               line=dict(width=0.8, color='#c27c2c')))
    rows = [r for r in rama['rows'] if r['rama_class'] == rama_class]
    colours = {'Favoured': _p()['cobalt'], 'Allowed': '#D98E04', 'Outlier': '#D62839'}
    for ev, colour in colours.items():
        sel = [r for r in rows if r['evaluation'] == ev]
        if sel:
            fig.add_trace(go.Scatter(x=[r['phi'] for r in sel], y=[r['psi'] for r in sel], mode='markers', name=ev,
                                     marker=dict(size=7 if ev == 'Outlier' else 5, color=colour,
                                                 symbol='x' if ev == 'Outlier' else 'circle'),
                                     text=[f"{r['chain_id']} {r['residue_name']} {r['residue_id']}" for r in sel],
                                     hovertemplate='%{text}<br>φ %{x:.1f}°, ψ %{y:.1f}°<extra>' + ev + '</extra>'))
    fig.update_layout(title=dict(text=f"{CLASS_LABELS[rama_class]} (n = {len(rows)})", x=0.5),
                      xaxis=dict(title='φ (°)', range=[-180, 180], dtick=60, constrain='domain', showgrid=True),
                      yaxis=dict(title='ψ (°)', range=[-180, 180], dtick=60),
                      height=470, font=FONT, template=_tpl(), margin=dict(l=50, r=20, t=50, b=50),
                      legend=dict(orientation='h', y=-0.18))
    return fig


def contact_map_plot(cm: Dict[str, Any], max_cells: int = 1200) -> go.Figure:
    """Residue contact map; above max_cells residues each cell is the share of residue pairs in contact in a bin."""
    keys = cm['residues']
    n = len(keys)
    p = _p()
    labels = [f"{k['chain_id']}:{k['residue_name']}{k['residue_id']}" for k in keys]
    if n <= max_cells:
        fig = go.Figure(go.Heatmap(z=cm['matrix'].astype(int), x=labels, y=labels, showscale=False,
                                   colorscale=[[0, p['panel']], [1, p['cobalt']]],
                                   hovertemplate='%{x} and %{y}<extra></extra>'))
        sub = f"{n:,} residues; a filled cell means the two residues are in contact"
    else:
        edges = np.linspace(0, n, max_cells + 1).astype(int)
        b = np.searchsorted(edges, np.arange(n), side='right') - 1
        m = np.asarray(cm['matrix'], dtype=float)
        acc = np.zeros((max_cells, max_cells)); np.add.at(acc, (b[:, None], b[None, :]), m)
        cnt = np.bincount(b, minlength=max_cells).astype(float)
        z = acc / np.outer(cnt, cnt)
        mid = [labels[min(n - 1, (edges[i] + edges[i + 1]) // 2)] for i in range(max_cells)]
        fig = go.Figure(go.Heatmap(z=z, x=mid, y=mid, colorscale=[[0, p['panel']], [1, p['cobalt']]], zmin=0, zmax=1,
                                   colorbar=dict(title='Share in contact', thickness=12),
                                   hovertemplate='near %{x} and %{y}<br>%{z:.0%} of residue pairs in contact<extra></extra>'))
        sub = f"{n:,} residues, drawn as {max_cells} × {max_cells} cells of about {n / max_cells:.1f} residues each"
    fig.update_layout(height=620, font=FONT, template=_tpl(), margin=dict(l=40, r=20, t=40, b=40),
                      xaxis=dict(showticklabels=False, title='Residue (sequence order, all chains)'),
                      yaxis=dict(showticklabels=False, title='Residue', autorange='reversed', scaleanchor='x'))
    _note(fig, sub)
    return fig


def residue_profile(rows, y_key: str, y_title: str, colour_key: str | None = None, colours: Dict[str, str] | None = None,
                    hlines=None, height: int = 330) -> go.Figure:
    """A per-residue line or coloured-marker profile across all chains (x = chain:residue)."""
    x = [f"{r['chain_id']}:{r['residue_id']}" for r in rows]
    fig = go.Figure()
    fig.add_trace(go.Scatter(x=x, y=[r[y_key] for r in rows], mode='lines', line=dict(color=_p()['line'], width=1.2),
                             hoverinfo='skip', showlegend=False))
    if colour_key and colours:
        for name, colour in colours.items():
            sel = [r for r in rows if r.get(colour_key) == name]
            if sel:
                fig.add_trace(go.Scatter(x=[f"{r['chain_id']}:{r['residue_id']}" for r in sel], y=[r[y_key] for r in sel],
                                         mode='markers', name=name, marker=dict(size=6, color=colour),
                                         text=[r['residue_name'] for r in sel],
                                         hovertemplate='%{text} %{x}<br>' + y_title + ' %{y:.2f}<extra>' + name + '</extra>'))
    else:
        fig.add_trace(go.Scatter(x=x, y=[r[y_key] for r in rows], mode='markers', marker=dict(size=5, color=_p()['cobalt']),
                                 text=[r['residue_name'] for r in rows], showlegend=False,
                                 hovertemplate='%{text} %{x}<br>' + y_title + ' %{y:.2f}<extra></extra>'))
    for y, label in (hlines or []):
        fig.add_hline(y=y, line=dict(color=_p()['muted'], dash='dash', width=1.2), annotation_text=label,
                      annotation_position='top left', annotation_font=dict(size=13, color=_p()['muted']))
    fig.update_layout(height=height, font=FONT, template=_tpl(), margin=dict(l=60, r=20, t=30, b=40),
                      xaxis=dict(type='category', title='Residue (chain:number)', showticklabels=len(rows) <= 150,
                                 rangeslider=dict(visible=len(rows) > 300, thickness=0.06)),
                      yaxis=dict(title=y_title), legend=dict(orientation='h', y=1.12), hovermode='closest')
    return fig


def heatmap(z, title: str, colorscale='Viridis', zmin=None, zmax=None, labels=None, colorbar_title='',
            axis_title: str = 'Residue', subtitle: str = '', hover: str = '') -> go.Figure:
    fig = go.Figure(go.Heatmap(z=z, x=labels, y=labels, colorscale=colorscale, zmin=zmin, zmax=zmax,
                               colorbar=dict(title=colorbar_title, thickness=12),
                               hovertemplate=hover or ('%{x} and %{y}: %{z:.2f}<extra></extra>' if labels is not None
                                                       else 'x %{x}, y %{y}: %{z:.2f}<extra></extra>')))
    fig.update_layout(title=dict(text=title, x=0, xanchor='left'), height=540, font=FONT, template=_tpl(),
                      margin=dict(l=60, r=20, t=70 if subtitle else 50, b=50),
                      xaxis=dict(title=axis_title), yaxis=dict(title=axis_title, autorange='reversed', scaleanchor='x'))
    if subtitle:
        fig.add_annotation(text=subtitle, xref='paper', yref='paper', x=0, y=1.02, yanchor='bottom', xanchor='left',
                           showarrow=False, font=dict(size=13, color=_p()['muted']))
    return fig


def two_series(x, y1, y2, name1: str, name2: str, y1_title: str, y2_title: str, height: int = 380,
               colours=('cobalt', 'teal')) -> go.Figure:
    """Two per-residue series on twin y axes; each axis title is coloured like its line."""
    p = _p()
    c1, c2 = p[colours[0]], p[colours[1]]
    fig = make_subplots(specs=[[{'secondary_y': True}]])
    fig.add_trace(go.Scatter(x=x, y=y1, name=name1, mode='lines', line=dict(color=c1, width=1.8),
                             hovertemplate='%{x}: %{y:.2f}<extra>' + name1 + '</extra>'), secondary_y=False)
    fig.add_trace(go.Scatter(x=x, y=y2, name=name2, mode='lines', line=dict(color=c2, width=1.6),
                             hovertemplate='%{x}: %{y:.2f}<extra>' + name2 + '</extra>'), secondary_y=True)
    fig.update_yaxes(title_font=dict(color=c1), secondary_y=False)
    fig.update_yaxes(title_font=dict(color=c2), showgrid=False, secondary_y=True)
    fig.update_yaxes(title_text=y1_title, secondary_y=False)
    fig.update_yaxes(title_text=y2_title, secondary_y=True)
    fig.update_layout(height=height, font=FONT, template=_tpl(), margin=dict(l=60, r=60, t=30, b=40),
                      xaxis=dict(type='category', title='Residue (chain:number)', showticklabels=len(x) <= 150,
                                 rangeslider=dict(visible=len(x) > 300, thickness=0.06)),
                      legend=dict(orientation='h', y=1.12), hovermode='x unified')
    return fig


def line(x, ys: Dict[str, list], x_title: str, y_title: str, height: int = 330, zero: bool = False) -> go.Figure:
    fig = go.Figure()
    for name, y in ys.items():
        fig.add_trace(go.Scatter(x=x, y=y, name=name, mode='lines', line=dict(width=1.8)))
    if zero:
        fig.add_hline(y=0, line=dict(color=_p()['muted'], width=1, dash='dot'))
    fig.update_layout(height=height, font=FONT, template=_tpl(), margin=dict(l=60, r=20, t=30, b=40),
                      xaxis=dict(title=x_title), yaxis=dict(title=y_title), legend=dict(orientation='h', y=1.12),
                      hovermode='x unified')
    return fig


def composition_bar(letters, percents, counts) -> go.Figure:
    p = _p()
    fig = go.Figure(go.Bar(x=letters, y=percents, marker_color=p['cobalt'], customdata=counts,
                           hovertemplate='%{x}: %{y:.1f}% (%{customdata} residues)<extra></extra>'))
    fig.update_layout(height=340, font=FONT, template=_tpl(), margin=dict(l=60, r=20, t=20, b=50),
                      xaxis=dict(title='Amino acid (one-letter code)'), yaxis=dict(title='Share of residues (%)'), bargap=0.25)
    return fig
