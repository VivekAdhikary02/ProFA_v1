"""
ProFA design layer.

Native Streamlit theming (.streamlit/config.toml) sets fonts, colours and radii for every widget in
light and dark. This module adds what the theme cannot express: page headers, readout strips, chips,
the structure card, results tables and the analysis overlay, and exposes the palette to plots and
the 3D viewer.
"""

from __future__ import annotations

import re
import html
from pathlib import Path
from typing import Iterable, List, Optional, Sequence, Tuple

import streamlit as st

ASSETS = Path(__file__).parent / 'assets'

PALETTES = {
    'light': {'bg': '#F6F7F9', 'panel': '#FFFFFF', 'sunk': '#ECEFF4', 'ink': '#141C2E', 'muted': '#4A5468',
              'line': '#AEB9C8', 'hair': '#CDD5E0', 'cobalt': '#2350C7', 'rose': '#C8325E', 'teal': '#12867A',
              'amber': '#B7791F', 'row': '#F3F5F9'},
    'dark': {'bg': '#0E1522', 'panel': '#151E2E', 'sunk': '#1A2436', 'ink': '#E8ECF4', 'muted': '#AEB8C9',
             'line': '#2A374F', 'hair': '#222E44', 'cobalt': '#7A98F7', 'rose': '#F06A93', 'teal': '#3CC4B2',
             'amber': '#F2B33D', 'row': '#172134'},
}


def theme_type() -> str:
    try:
        t = st.context.theme.type
        return 'dark' if t == 'dark' else 'light'
    except Exception:
        return 'light'


def is_dark() -> bool:
    return theme_type() == 'dark'


def palette() -> dict:
    return PALETTES[theme_type()]


def _css(p: dict) -> str:
    return f"""
:root {{
  --pf-bg:{p['bg']}; --pf-panel:{p['panel']}; --pf-sunk:{p['sunk']}; --pf-ink:{p['ink']}; --pf-muted:{p['muted']};
  --pf-line:{p['line']}; --pf-hair:{p['hair']}; --pf-cobalt:{p['cobalt']}; --pf-rose:{p['rose']}; --pf-teal:{p['teal']};
  --pf-row:{p['row']};
}}
/* page frame */
.block-container {{ max-width: 1320px; padding-top: 2.2rem; padding-bottom: 4rem; }}
[data-testid="stAppDeployButton"], [data-testid="stStatusWidget"], .st-key-pf_theme_rerun, .st-key-pf_reset {{ display: none !important; }}
.stLogo, [data-testid="stSidebarLogo"], [data-testid="stHeaderLogo"] {{ cursor: pointer; }}
h1, h2, h3 {{ letter-spacing: -0.012em; }}
[data-testid="stMarkdownContainer"] p, [data-testid="stMarkdownContainer"] li {{ line-height: 1.6; }}
[data-testid="stMarkdownContainer"] li {{ margin-bottom: 0.2rem; }}
[data-testid="stCaptionContainer"], [data-testid="stCaptionContainer"] p {{ color: var(--pf-muted); line-height: 1.55; max-width: 95ch; font-size: 0.94rem !important; }}
[data-testid="stWidgetLabel"] p {{ font-size: 0.97rem !important; font-weight: 500; }}
[data-testid="stTooltipHoverTarget"] svg {{ width: 1rem; height: 1rem; }}
[data-testid="stExpander"] summary p {{ font-size: 1rem !important; font-weight: 500; }}
[data-testid="stTabs"] button p {{ font-size: 1rem !important; }}
.stButton button p, .stDownloadButton button p, [data-testid="stFormSubmitButton"] button p, [data-testid="stPageLink"] p {{ font-size: 0.98rem !important; font-weight: 500; }}
code {{ font-size: 0.86em; }}
[data-testid="stMainBlockContainer"] hr {{ margin: 0.9rem 0 !important; }}
[data-testid="stMainBlockContainer"] h5 {{ margin: 0 0 0.55rem 0; padding: 0; font-size: 1.08rem; }}

/* page header */
.pf-head {{ margin: 0 0 0.35rem 0; }}
.pf-head h1 {{ font-size: 2.25rem; line-height: 1.12; margin: 0 0 0.4rem 0; padding: 0; letter-spacing: -0.015em; }}
.pf-head p.pf-lead {{ color: var(--pf-muted); font-size: 1.1rem; line-height: 1.5; max-width: 68ch; margin: 0; }}
.pf-chips {{ display: flex; flex-wrap: wrap; gap: 8px; margin: 0.75rem 0 0 0; }}
.pf-chip {{ display: inline-flex; align-items: center; gap: 6px; padding: 3px 11px; border: 1px solid var(--pf-line);
           border-radius: 999px; font-size: 0.9rem; color: var(--pf-muted); background: var(--pf-panel); }}
.pf-chip b {{ color: var(--pf-ink); font-weight: 600; }}
.pf-rule {{ height: 1px; background: var(--pf-line); margin: 1rem 0 1.4rem 0; border: 0; }}

/* section titles drawn by st.subheader inside pages */
[data-testid="stMainBlockContainer"] h3 {{ margin-top: 1.6rem; }}

/* readout strip: metrics as instrument cells divided by thin rules, not cards */
[data-testid="stMetric"] {{ border-left: 2px solid var(--pf-line); padding: 1px 0 1px 12px; }}
[data-testid="stMetricLabel"] p {{ color: var(--pf-muted); font-size: 0.9rem !important; }}
[data-testid="stMetricValue"] {{ font-size: 1.55rem !important; font-weight: 700; font-variant-numeric: tabular-nums;
                                 letter-spacing: -0.01em; }}
.pf-readout {{ display: flex; flex-wrap: wrap; border: 1px solid var(--pf-line);
              border-radius: 10px; background: var(--pf-panel); overflow: hidden; margin: 0.4rem 0 0.8rem 0; }}
.pf-readout > div {{ flex: 1 1 170px; padding: 14px 18px 15px 18px; border-right: 1px solid var(--pf-hair); border-bottom: 1px solid var(--pf-hair);
                    margin-right: -1px; margin-bottom: -1px; }}
.pf-readout span {{ display: block; font-size: 0.9rem; color: var(--pf-muted); margin-bottom: 4px; line-height: 1.3; }}
.pf-readout b {{ display: block; font-size: 1.5rem; font-weight: 700; color: var(--pf-ink); font-variant-numeric: tabular-nums;
                letter-spacing: -0.01em; }}
.pf-readout .kappa b {{ color: var(--pf-rose); }}
.pf-readout small {{ display: block; font-size: 0.86rem; color: var(--pf-muted); margin-top: 3px; }}

/* key findings */
.pf-findings {{ margin: 0.3rem 0 0.6rem 0; padding: 0; list-style: none; max-width: 100ch; font-size: 1.02rem; }}
.pf-findings li {{ position: relative; padding: 10px 0 10px 26px; line-height: 1.5; border-bottom: 1px solid var(--pf-hair); }}
.pf-findings li:last-child {{ border-bottom: 0; }}
.pf-findings li::before {{ content: ""; position: absolute; left: 5px; top: 19px; width: 9px; height: 9px; border-radius: 50%;
                           background: var(--pf-cobalt); }}
.pf-findings li.kappa::before {{ background: var(--pf-rose); }}

/* results tables (render_table) */
.profa-table-wrap {{ border: 1px solid var(--pf-line); border-radius: 10px; overflow: auto; background: var(--pf-panel);
                    margin: 0.35rem 0 0.9rem 0; }}
table.profa-table {{ width: 100%; margin: 0 !important; border-collapse: collapse; font-size: 0.96rem; font-variant-numeric: tabular-nums; }}
table.profa-table th {{ position: sticky; top: 0; z-index: 1; background: var(--pf-sunk); color: var(--pf-ink); font-weight: 600;
                       font-size: 0.9rem; text-align: center !important; padding: 10px 10px; border-bottom: 1px solid var(--pf-line);
                       white-space: normal; line-height: 1.3; min-width: 4.2em; vertical-align: middle; }}
table.profa-table td {{ text-align: center; white-space: normal; max-width: 30em; overflow-wrap: anywhere; line-height: 1.35; padding: 8px 12px; border-bottom: 1px solid var(--pf-hair); color: var(--pf-ink); }}
table.profa-table tbody tr:nth-child(even) td {{ background: var(--pf-row); }}
table.profa-table tbody tr:hover td {{ background: var(--pf-sunk); }}
table.profa-table tbody tr:last-child td {{ border-bottom: 0; }}

/* sidebar: structure card and footer */
.pf-struct {{ border: 1px solid var(--pf-line); border-radius: 12px; padding: 15px 16px; background: var(--pf-panel); margin: 2px 0 8px 0; }}
.pf-struct .id {{ font-size: 1.5rem; font-weight: 700; color: var(--pf-ink); letter-spacing: -0.01em; line-height: 1.1; }}
.pf-struct .title {{ color: var(--pf-muted); font-size: 0.9rem; margin: 5px 0 11px 0; line-height: 1.4; }}
.pf-struct dl {{ display: grid; grid-template-columns: auto 1fr; gap: 5px 12px; margin: 0; font-size: 0.92rem; padding-top: 10px; border-top: 1px solid var(--pf-hair); }}
.pf-struct dt {{ color: var(--pf-muted); }} .pf-struct dd {{ margin: 0; color: var(--pf-ink); text-align: right; font-variant-numeric: tabular-nums; }}
.pf-empty .id {{ font-size: 1.15rem; }}
.pf-empty ol {{ margin: 10px 0 0 0; padding: 0; list-style: none; counter-reset: pfs; }}
.pf-empty li {{ counter-increment: pfs; position: relative; padding: 0 0 9px 32px; font-size: 0.93rem; line-height: 1.45; color: var(--pf-muted); }}
.pf-empty li b {{ color: var(--pf-ink); }}
.pf-empty li::before {{ content: counter(pfs); position: absolute; left: 0; top: 0; width: 22px; height: 22px; border-radius: 50%;
                        background: var(--pf-sunk); color: var(--pf-cobalt); font-weight: 700; font-size: 0.8rem;
                        display: flex; align-items: center; justify-content: center; }}
.pf-foot {{ font-size: 0.86rem; color: var(--pf-muted); line-height: 1.55; margin-top: 10px; }}
[data-testid="stSidebar"][data-collapsed="false"] {{ min-width: 300px; }}
.stApp:has([data-testid="stSidebar"][data-collapsed="true"]) .block-container {{ max-width: 1640px; }}
[data-testid="stSidebarNav"] {{ padding-top: 0.2rem; }}
[data-testid="stSidebarNav"] a {{ padding-top: 0.3rem; padding-bottom: 0.3rem; border-radius: 8px; }}
[data-testid="stSidebarNav"] a span {{ font-size: 1rem !important; line-height: 1.35; }}
[data-testid="stSidebarNav"] a[aria-current="page"] span {{ font-weight: 700; }}
[data-testid="stNavSectionHeader"], [data-testid="stNavSectionHeader"] span {{ font-size: 0.88rem !important; font-weight: 700 !important; color: var(--pf-muted) !important; margin-top: 0.6rem; }}
[data-testid="stSidebarNavSeparator"] {{ margin: 0.4rem 0; }}

.pf-toc {{ position: sticky; top: 1.5rem; border-left: 2px solid var(--pf-line); padding: 2px 0 2px 14px; }}
.pf-toc .h {{ font-weight: 700; font-size: 0.95rem; margin-bottom: 6px; color: var(--pf-ink); }}
.pf-toc a {{ display: block; padding: 4px 0; font-size: 0.97rem; color: var(--pf-muted) !important; text-decoration: none; }}
.pf-toc a:hover {{ color: var(--pf-cobalt) !important; }}

/* home */
.pf-capabilities {{ display: grid; grid-template-columns: repeat(auto-fit, minmax(300px, 1fr)); gap: 0 34px; margin-top: 0.4rem; }}
.pf-capabilities > div {{ padding: 12px 0 14px 0; border-top: 1px solid var(--pf-line); }}
.pf-capabilities .t {{ font-size: 1.08rem; font-weight: 700; margin: 0 0 3px 0; color: var(--pf-ink); }}
.pf-capabilities p {{ font-size: 0.98rem; color: var(--pf-muted); margin: 0; line-height: 1.55; }}
.pf-capabilities .t .k {{ color: var(--pf-rose); }}
.pf-legend {{ line-height: 2; font-size: 0.93rem; color: var(--pf-ink); }}
.pf-legend i {{ display: inline-block; width: 14px; height: 14px; border-radius: 3px; margin: 0 5px -1px 0;
               border: 1px solid rgba(0,0,0,0.25); }}
.pf-legend span {{ margin-right: 14px; white-space: nowrap; }}

/* "How to read this" notes under charts */
.pf-howto {{ border-left: 3px solid var(--pf-cobalt); background: color-mix(in srgb, var(--pf-cobalt) 5%, var(--pf-panel));
            border-radius: 0 10px 10px 0; padding: 11px 16px 9px 16px; margin: 0.2rem 0 1.2rem 0; max-width: 110ch; }}
.pf-howto b {{ font-size: 0.95rem; color: var(--pf-ink); }}
.pf-howto ul {{ margin: 5px 0 0 0; padding-left: 1.1rem; }}
.pf-howto li {{ font-size: 0.95rem; color: var(--pf-muted); line-height: 1.55; margin: 0 0 3px 0; }}
.pf-howto li b, .pf-howto li strong {{ color: var(--pf-ink); font-size: inherit; }}

/* text: justified body copy; boxes of results: centred */
[data-testid="stMainBlockContainer"] [data-testid="stMarkdownContainer"] p,
[data-testid="stMainBlockContainer"] [data-testid="stMarkdownContainer"] li,
[data-testid="stMainBlockContainer"] [data-testid="stCaptionContainer"] p,
.pf-head p.pf-lead, .pf-howto li, .pf-findings li, .pf-info-lead {{ text-align: justify; hyphens: auto; -webkit-hyphens: auto; }}
.pf-readout > div, .pf-readout span, .pf-readout b, .pf-readout small {{ text-align: center; }}
/* controls are not body text: no justification or hyphenation on labels, buttons, tabs, links and options */
[data-testid="stMainBlockContainer"] [data-testid="stWidgetLabel"] p,
[data-testid="stMainBlockContainer"] [data-testid="stCheckbox"] p, [data-testid="stMainBlockContainer"] [data-testid="stToggle"] p,
[data-testid="stMainBlockContainer"] [data-testid="stRadio"] p, [data-testid="stMainBlockContainer"] [data-testid="stExpander"] summary p,
[data-testid="stMainBlockContainer"] [data-baseweb="tab"] p, [data-testid="stMainBlockContainer"] [data-testid="stPageLink"] p,
[data-testid="stMainBlockContainer"] [data-testid="stFileUploader"] p, [data-testid="stMainBlockContainer"] [data-testid="stTooltipContent"] p {{
    text-align: left; hyphens: manual; -webkit-hyphens: manual; }}
[data-testid="stMainBlockContainer"] button p, [data-testid="stMainBlockContainer"] button [data-testid="stMarkdownContainer"] p {{ text-align: center; hyphens: manual; -webkit-hyphens: manual; }}
.stButton button, .stDownloadButton button, .stFormSubmitButton button {{ height: auto; min-height: 2.6rem; }}
.stButton button p, .stDownloadButton button p, .stFormSubmitButton button p {{ white-space: normal; line-height: 1.25; overflow-wrap: normal; word-break: keep-all; }}
[data-testid="stMetricLabel"], [data-testid="stMetricLabel"] * {{ white-space: normal !important; overflow: visible !important; text-overflow: clip !important; }}
[data-baseweb="tag"] {{ max-width: 100% !important; height: auto !important; }}
[data-baseweb="tag"] span {{ max-width: none !important; white-space: normal !important; overflow: visible !important; text-overflow: clip !important; line-height: 1.3; padding: 3px 0; }}
[data-testid="stMetricLabel"] p {{ text-align: center; hyphens: manual; line-height: 1.3; }}
[data-testid="stMetricValue"], [data-testid="stMetricValue"] * {{ white-space: normal !important; overflow: visible !important; text-overflow: clip !important; }}
[data-testid="stPageLink"] a {{ height: auto; }} [data-testid="stPageLink"] p, [data-testid="stPageLink"] span {{ white-space: normal; overflow: visible; text-overflow: clip; }}
[data-testid="stMetric"] {{ text-align: center; }}
[data-testid="stMetric"] > div, [data-testid="stMetricLabel"], [data-testid="stMetricValue"], [data-testid="stMetricDelta"] {{
    justify-content: center; text-align: center; margin-left: auto; margin-right: auto; }}
[data-testid="stMetricLabel"] > div {{ justify-content: center; }}
.pf-step, .pf-step p {{ text-align: center; }}
.pf-step .t {{ display: block; margin-top: 6px; }}
.pf-step .n {{ margin: 0 auto; display: flex; }}
.pf-notes > div, .pf-notes span {{ text-align: center; }}
.pf-cols > div, .pf-cols span {{ text-align: center; }}
.pf-flow .box {{ text-align: center; }}
.pf-flow .pf-tags {{ justify-content: center; }}
.pf-runmap li {{ padding: 0; text-align: center; }}
.pf-runmap i {{ position: static; margin: 0 auto 6px auto; }}
.pf-capabilities > div {{ text-align: center; }}
.pf-capabilities p {{ text-align: center; }}
.pf-struct {{ text-align: center; }}
.pf-struct dl {{ justify-items: center; }}
.pf-empty ol {{ text-align: left; }}
.pf-legend {{ text-align: center; }}
[data-testid="stMarkdownContainer"] table {{ margin: 0.4rem auto 1rem auto; border-collapse: collapse; }}
[data-testid="stMarkdownContainer"] table th, [data-testid="stMarkdownContainer"] table td {{ text-align: center !important;
    border: 1px solid var(--pf-line); padding: 7px 12px; }}
[data-testid="stMarkdownContainer"] table th {{ background: var(--pf-sunk); }}
.pf-pair {{ text-align: center; color: var(--pf-muted); font-size: 0.92rem; line-height: 1.45; margin-top: 2px; }}

/* no top-right menu: the theme switch in the sidebar drives Streamlit's theme behind the scenes */
[data-testid="stMainMenu"], [data-testid="stToolbarActions"] {{ visibility: hidden !important; }}
[data-testid="stExpandSidebarButton"], [data-testid="stHeaderLogo"] {{ visibility: visible !important; }}
/* the top bar holds only the reopen button now: make it see-through so it never covers page titles */
[data-testid="stHeader"] {{ background: transparent !important; pointer-events: none; }}
[data-testid="stHeader"] [data-testid="stExpandSidebarButton"], [data-testid="stHeader"] [data-testid="stHeaderLogo"],
[data-testid="stHeader"] a, [data-testid="stHeader"] button {{ pointer-events: auto; }}
[data-testid="stDecoration"] {{ display: none; }}
[data-testid="stMainMenuPopover"], div:has(> [data-testid="stMainMenuPopover"]) {{ opacity: 0 !important; visibility: hidden !important; pointer-events: none !important; }}

/* infographics (profa/ui/infographics.py) */
.pf-info {{ border: 1px solid var(--pf-line); border-radius: 14px; background: var(--pf-panel); padding: 22px 24px 20px 24px; margin: 1.2rem 0 0.4rem 0; }}
.pf-info-h {{ font-size: 1.22rem; font-weight: 700; color: var(--pf-ink); margin: 0 0 4px 0; letter-spacing: -0.01em; }}
.pf-info-lead {{ color: var(--pf-muted); margin: 0 0 6px 0; font-size: 1rem; }}
.pf-steps {{ display: grid; grid-template-columns: repeat(auto-fit, minmax(240px, 1fr)); gap: 18px 26px; margin-top: 14px; }}
.pf-step {{ position: relative; }}
.pf-step .art {{ background: var(--pf-sunk); border-radius: 10px; padding: 10px 12px; margin-bottom: 12px; }}
.pf-step .art svg {{ display: block; width: 100%; height: 92px; }}
.pf-step .n {{ display: inline-flex; width: 26px; height: 26px; border-radius: 50%; align-items: center; justify-content: center;
              background: var(--pf-cobalt); color: #fff; font-weight: 700; font-size: 0.9rem; margin-right: 8px; vertical-align: 1px; }}
.pf-step .t {{ display: inline; font-weight: 700; font-size: 1.06rem; color: var(--pf-ink); }}
.pf-step p {{ margin: 6px 0 0 0; color: var(--pf-muted); font-size: 0.97rem; line-height: 1.55; }}
.pf-step svg .lbl {{ fill: var(--pf-muted); font-size: 15px; font-weight: 700; }}
.pf-step svg .a {{ fill: var(--pf-cobalt); }} .pf-step svg .a.gap {{ fill: none; stroke: var(--pf-cobalt); stroke-width: 2; stroke-dasharray: 3 2; }}
.pf-step svg .b {{ fill: var(--pf-rose); }}
.pf-step svg .link {{ stroke: var(--pf-muted); stroke-width: 1.6; opacity: .55; }}
.pf-step svg .tr-a {{ fill: none; stroke: var(--pf-cobalt); stroke-width: 3; stroke-linejoin: round; stroke-linecap: round; }}
.pf-step svg .tr-b {{ fill: none; stroke: var(--pf-rose); stroke-width: 3; stroke-linejoin: round; stroke-linecap: round; opacity: .85; }}
.pf-step svg .pa {{ fill: var(--pf-cobalt); }} .pf-step svg .pb {{ fill: var(--pf-rose); }}
.pf-step svg .shift {{ stroke: var(--pf-ink); stroke-width: 1.6; stroke-dasharray: 2 2; }}
.pf-step svg .base {{ stroke: var(--pf-muted); stroke-width: 1.4; }}
.pf-step svg .bar {{ fill: var(--pf-muted); opacity: .55; }} .pf-step svg .big {{ fill: var(--pf-rose); }}
.pf-step svg .paper {{ fill: var(--pf-panel); stroke: var(--pf-line); stroke-width: 1.4; }}
.pf-step svg .file {{ fill: var(--pf-panel); stroke: var(--pf-cobalt); stroke-width: 1.6; }}
.pf-step svg .mono {{ fill: var(--pf-ink); font-size: 14px; font-weight: 600; font-family: 'IBM Plex Mono', monospace; }}
.pf-step svg .small {{ fill: var(--pf-cobalt); font-size: 13px; font-weight: 700; }}
.pf-step svg .mini {{ fill: none; stroke: var(--pf-rose); stroke-width: 2; stroke-linejoin: round; }}
.pf-step svg .track {{ fill: var(--pf-line); }} .pf-step svg .fill {{ fill: var(--pf-cobalt); }}
.pf-step svg .hdr {{ fill: var(--pf-cobalt); opacity: .18; }} .pf-step svg .rule {{ stroke: var(--pf-line); stroke-width: 1.2; }}
.pf-scale {{ margin: 18px 6px 6px 6px; }}
.pf-scale .bar {{ position: relative; height: 12px; border-radius: 6px;
                 background: linear-gradient(90deg, var(--pf-line) 0%, var(--pf-line) 17%, color-mix(in srgb, var(--pf-cobalt) 45%, var(--pf-line)) 50%, var(--pf-cobalt) 100%); }}
.pf-scale .bar i {{ position: absolute; top: -5px; width: 2px; height: 22px; background: var(--pf-ink); }}
.pf-scale .ticks {{ position: relative; height: 3.4em; margin-top: 8px; }}
.pf-scale .ticks span {{ position: absolute; transform: translateX(-50%); text-align: center; font-weight: 700; font-size: 0.95rem;
                        color: var(--pf-ink); line-height: 1.35; white-space: nowrap; }}
.pf-scale .ticks span:first-child {{ transform: none; text-align: left; }}
.pf-scale .ticks span:last-child {{ transform: translateX(-100%); text-align: right; }}
.pf-scale .ticks em {{ font-style: normal; font-weight: 400; color: var(--pf-muted); font-size: 0.9rem; }}
.pf-scale .cap {{ color: var(--pf-muted); font-size: 0.92rem; margin-top: 4px; }}
.pf-notes {{ display: grid; grid-template-columns: repeat(auto-fit, minmax(240px, 1fr)); gap: 14px 26px; margin-top: 18px;
            padding-top: 16px; border-top: 1px solid var(--pf-hair); }}
.pf-notes b {{ display: block; font-size: 1.02rem; margin-bottom: 3px; color: var(--pf-ink); }}
.pf-notes span {{ color: var(--pf-muted); font-size: 0.96rem; line-height: 1.55; }}
.pf-cols {{ display: grid; grid-template-columns: repeat(auto-fit, minmax(190px, 1fr)); gap: 16px 22px; margin-top: 12px; }}
.pf-cols > div {{ border-top: 3px solid var(--pf-cobalt); padding-top: 9px; }}
.pf-cols > div.kappa {{ border-top-color: var(--pf-rose); }}
.pf-cols b {{ display: block; margin-bottom: 6px; font-size: 1.02rem; }}
.pf-cols span {{ display: block; color: var(--pf-muted); font-size: 0.95rem; line-height: 1.65; }}
.pf-runmap {{ list-style: none; margin: 14px 0 0 0; padding: 0; display: grid; grid-template-columns: repeat(auto-fit, minmax(260px, 1fr)); gap: 18px 26px; }}
.pf-runmap li {{ position: relative; padding: 0 0 0 40px; }}
.pf-runmap i {{ position: absolute; left: 0; top: 0; width: 28px; height: 28px; border-radius: 50%; display: flex; align-items: center;
               justify-content: center; font-style: normal; font-weight: 700; font-size: 0.9rem; color: #fff; background: var(--pf-cobalt); }}
.pf-runmap li:first-child i {{ background: var(--pf-rose); }}
.pf-runmap b {{ display: block; font-size: 1.02rem; line-height: 1.75; }}
.pf-runmap span {{ display: block; color: var(--pf-muted); font-size: 0.94rem; line-height: 1.5; }}
.pf-flow {{ display: flex; align-items: stretch; gap: 10px; margin-top: 16px; flex-wrap: wrap; }}
.pf-flow .box {{ flex: 1 1 118px; border: 1px solid var(--pf-line); border-radius: 11px; padding: 12px 14px; background: var(--pf-bg); }}
.pf-flow .box.wide {{ flex: 2.6 1 270px; border-color: color-mix(in srgb, var(--pf-cobalt) 45%, var(--pf-line)); }}
.pf-flow .box b {{ display: block; font-size: 1.02rem; margin-bottom: 4px; }}
.pf-flow .box > span {{ color: var(--pf-muted); font-size: 0.94rem; line-height: 1.5; }}
.pf-flow .arr {{ width: 26px; flex: 0 0 26px; align-self: center; fill: none; stroke: var(--pf-muted); stroke-width: 2; stroke-linecap: round; stroke-linejoin: round; }}
.pf-flow.side {{ margin-top: 12px; }} .pf-flow.side .box {{ border-style: dashed; }}
.pf-tags {{ display: flex; flex-wrap: wrap; gap: 6px; margin-top: 4px; }}
.pf-tags span {{ font-size: 0.88rem; padding: 2px 9px; border-radius: 999px; background: var(--pf-panel); border: 1px solid var(--pf-line); }}
@media (max-width: 760px) {{ .pf-flow .arr {{ transform: rotate(90deg); flex-basis: 100%; height: 22px; }} }}

/* motion: readout sweep, findings in sequence, fingerprint draw, responsive hover */
.pf-readout {{ position: relative; }}
.pf-readout::after {{ content: ""; position: absolute; inset: 0; pointer-events: none;
    background: linear-gradient(100deg, transparent 0%, color-mix(in srgb, var(--pf-cobalt) 14%, transparent) 45%, transparent 70%);
    transform: translateX(-100%); animation: pfSweep 1.15s cubic-bezier(.2,.7,.2,1) .1s 1 forwards; }}
@keyframes pfSweep {{ to {{ transform: translateX(100%); }} }}
.pf-readout b {{ animation: pfRise .5s ease-out both; }}
@keyframes pfRise {{ from {{ opacity: 0; transform: translateY(5px); }} to {{ opacity: 1; transform: none; }} }}
.pf-findings li {{ animation: pfRise .45s ease-out both; }}
.pf-findings li:nth-child(2) {{ animation-delay: .07s; }} .pf-findings li:nth-child(3) {{ animation-delay: .14s; }}
.pf-findings li:nth-child(4) {{ animation-delay: .21s; }} .pf-findings li:nth-child(5) {{ animation-delay: .28s; }}
.pf-findings li:nth-child(6) {{ animation-delay: .35s; }} .pf-findings li:nth-child(n+7) {{ animation-delay: .42s; }}
.pf-print {{ margin: 0.7rem 0 0 0; max-width: 100%; }}
.pf-print svg {{ display: block; width: 100%; height: 60px; overflow: visible; }}
.pf-print .trace {{ fill: none; stroke: var(--pf-rose); stroke-width: 1.8; stroke-linejoin: round;
                    stroke-dasharray: 1; stroke-dashoffset: 1; animation: pfDraw 1.6s cubic-bezier(.3,.6,.2,1) .15s forwards; opacity: .9; }}
.pf-print .band {{ fill: var(--pf-sunk); }}
.pf-print .mid {{ stroke: var(--pf-line); stroke-width: 1; stroke-dasharray: 3 3; vector-effect: non-scaling-stroke; }}
.pf-print .flag {{ fill: var(--pf-rose); opacity: 0; animation: pfPop .3s ease-out 1.5s forwards; }}
.pf-print .brk {{ stroke: var(--pf-muted); stroke-width: 1; vector-effect: non-scaling-stroke; opacity: .5; }}
.pf-print figcaption {{ font-size: 0.88rem; color: var(--pf-muted); margin-top: 6px; line-height: 1.45; }}
@keyframes pfDraw {{ to {{ stroke-dashoffset: 0; }} }}
@keyframes pfPop {{ to {{ opacity: 1; }} }}
[data-testid="stSidebarNav"] a {{ transition: background .15s ease, transform .15s ease; }}
[data-testid="stSidebarNav"] a:hover {{ transform: translateX(2px); }}
[data-testid="stSidebarNav"] a[aria-current="page"] {{ box-shadow: inset 3px 0 0 var(--pf-rose); }}
.stButton button, .stDownloadButton button, [data-testid="stFormSubmitButton"] button, [data-testid="stPageLink"] a {{
    transition: transform .14s ease, box-shadow .14s ease, border-color .14s ease; }}
.stButton button:hover, .stDownloadButton button:hover, [data-testid="stFormSubmitButton"] button:hover {{
    transform: translateY(-1px); box-shadow: 0 6px 16px -10px color-mix(in srgb, var(--pf-cobalt) 70%, transparent); }}
.stButton button:active, .stDownloadButton button:active {{ transform: translateY(0); box-shadow: none; }}
@media (prefers-reduced-motion: reduce) {{
  .pf-readout::after, .pf-readout b, .pf-findings li, .pf-print .trace, .pf-print .flag {{ animation: none !important; }}
  .pf-print .trace {{ stroke-dashoffset: 0; }} .pf-print .flag {{ opacity: 1; }} .pf-readout::after {{ display: none; }}
}}

/* analysis overlay: the one orchestrated motion, an opening and closing kappa arc */
.loading-overlay {{ position: fixed; inset: 0; z-index: 999999; display: flex; flex-direction: column; align-items: center;
                   justify-content: center; background: color-mix(in srgb, var(--pf-bg) 88%, transparent); backdrop-filter: blur(3px); }}
.pf-arcmark {{ width: 120px; height: 90px; }}
.pf-arcmark .arc {{ stroke: var(--pf-rose); fill: none; stroke-width: 5; stroke-linecap: round; stroke-dasharray: 60 200;
                    animation: pfArc 1.6s ease-in-out infinite alternate; }}
.pf-arcmark .bond {{ stroke: var(--pf-muted); stroke-width: 4; stroke-linecap: round; opacity: .6; }}
.pf-arcmark .atom {{ fill: var(--pf-cobalt); }} .pf-arcmark .mid {{ fill: var(--pf-rose); }}
.loading-text {{ font-size: 1.3rem; font-weight: 700; color: var(--pf-ink); margin-top: 14px; }}
.loading-subtext {{ color: var(--pf-muted); font-size: 1.02rem; margin-top: 6px; height: 1.5em; position: relative; width: 520px;
                    text-align: center; }}
.loading-subtext span {{ position: absolute; left: 0; right: 0; opacity: 0; animation: pfStep 9.6s linear infinite; }}
.loading-subtext span:nth-child(2) {{ animation-delay: 1.6s; }} .loading-subtext span:nth-child(3) {{ animation-delay: 3.2s; }}
.loading-subtext span:nth-child(4) {{ animation-delay: 4.8s; }} .loading-subtext span:nth-child(5) {{ animation-delay: 6.4s; }}
.loading-subtext span:nth-child(6) {{ animation-delay: 8.0s; }}
@keyframes pfStep {{ 0% {{ opacity: 0; transform: translateY(4px); }} 3% {{ opacity: 1; transform: none; }} 15% {{ opacity: 1; }}
                     17%, 100% {{ opacity: 0; }} }}
@keyframes pfArc {{ from {{ stroke-dasharray: 18 200; }} to {{ stroke-dasharray: 78 200; }} }}
@media (prefers-reduced-motion: reduce) {{ .pf-arcmark .arc {{ animation: none; }} }}

/* narrow windows with the pane open: columns wrap onto new rows instead of being squeezed */
@media (max-width: 1000px) {{
  .stApp:has([data-testid="stSidebar"][data-collapsed="false"]) [data-testid="stMain"] [data-testid="stHorizontalBlock"] {{ flex-wrap: wrap; row-gap: 0.8rem; }}
  .stApp:has([data-testid="stSidebar"][data-collapsed="false"]) [data-testid="stMain"] [data-testid="stColumn"] {{
      flex: 1 1 210px !important; min-width: 210px !important; width: auto !important; }}
}}
@media (max-width: 760px) {{
  [data-testid="stMain"] [data-testid="stHorizontalBlock"] {{ flex-wrap: wrap; row-gap: 0.8rem; }}
  [data-testid="stMain"] [data-testid="stColumn"] {{ flex: 1 1 210px !important; min-width: 210px !important; width: auto !important; }}
}}
/* chips, upload hints and short buttons wrap rather than cut off */
[data-testid="stButtonGroup"] button, [data-testid="stButtonGroup"] button * {{ white-space: normal !important; overflow: visible !important;
    text-overflow: clip !important; height: auto; text-align: left; }}
[data-testid="stFileUploaderDropzoneInstructions"] *, [data-testid="stFileUploaderDropzone"] small {{ white-space: normal !important;
    overflow: visible !important; text-overflow: clip !important; }}
/* laptops: use the width */
@media (max-width: 1360px) {{ .block-container {{ padding-left: 2.2rem; padding-right: 2.2rem; }} }}
/* small screens */
@media (max-width: 760px) {{
  .pf-head h1 {{ font-size: 1.6rem; }}
  .block-container {{ padding-top: 1.2rem; }}
}}
"""


def inject() -> None:
    st.markdown(f"<style>{_css(palette())}</style>", unsafe_allow_html=True)


THEME_SWITCH = r"""<style>
@font-face{font-family:'ProFA Sans';font-weight:600;src:url('/app/static/fonts/atkinson-hyperlegible-next-latin-600-normal.woff2') format('woff2');}
html,body{margin:0;background:transparent;font-family:'ProFA Sans','Segoe UI',system-ui,sans-serif}
.lab{font-size:14px;font-weight:600;color:%MUTED%;margin:0 0 6px 2px}
.seg{display:flex;border:1px solid %LINE%;border-radius:10px;overflow:hidden;background:%PANEL%}
.seg button{flex:1;border:0;background:transparent;color:%INK%;font:600 14px 'ProFA Sans','Segoe UI',sans-serif;padding:7px 0;
            cursor:pointer;border-right:1px solid %LINE%;transition:background .15s;display:flex;align-items:center;justify-content:center;gap:6px}
.seg svg{width:16px;height:16px;fill:none;stroke:currentColor;stroke-width:1.9;stroke-linecap:round;stroke-linejoin:round}
.seg button:last-child{border-right:0}
.seg button:hover{background:%SUNK%}
.seg button.on{background:%COBALT%;color:#fff}
.seg button:focus-visible{outline:2px solid %COBALT%;outline-offset:-2px}
</style>
<div class="lab">Theme</div>
<div class="seg" role="radiogroup" aria-label="Theme">
<button data-t="System" role="radio" title="Follow the system setting"><svg viewBox="0 0 24 24"><rect x="3" y="4" width="18" height="12" rx="2"/><path d="M8 20h8M12 16v4"/></svg>System</button><button data-t="Light" role="radio" title="Light"><svg viewBox="0 0 24 24"><circle cx="12" cy="12" r="4"/><path d="M12 2v2M12 20v2M4.9 4.9l1.4 1.4M17.7 17.7l1.4 1.4M2 12h2M20 12h2M4.9 19.1l1.4-1.4M17.7 6.3l1.4-1.4"/></svg>Light</button><button data-t="Dark" role="radio" title="Dark"><svg viewBox="0 0 24 24"><path d="M20 14.5A8 8 0 1 1 9.5 4a6.5 6.5 0 0 0 10.5 10.5z"/></svg>Dark</button></div>
<script>
const P = window.parent, D = P.document;
function current(){ for (const k of Object.keys(P.localStorage)) if (k.startsWith('stActiveTheme-')) { try { return JSON.parse(P.localStorage[k]); } catch(e){} } return 'System'; }
function mark(){ const c = current(); document.querySelectorAll('button').forEach(b => { const on = b.dataset.t === c; b.classList.toggle('on', on); b.setAttribute('aria-checked', on); }); }
async function choose(name){
  const btn = D.querySelector('[data-testid="stMainMenuButton"]'); if (!btn) return;
  btn.click();
  for (let i = 0; i < 40; i++) { const it = D.querySelector(`[data-testid="stMainMenuItem-theme-${name}"]`); if (it) { it.click(); break; }
    await new Promise(r => setTimeout(r, 40)); }
  closeMenu();
  setTimeout(() => { closeMenu(); mark(); const r = D.querySelector('.st-key-pf_theme_rerun button'); if (r) r.click(); }, 160);
}
function closeMenu(){                          // Streamlit keeps its menu open after a theme is chosen: close it
  if (!D.querySelector('[data-testid="stMainMenuPopover"]')) return;
  D.dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', code: 'Escape', keyCode: 27, bubbles: true }));
  D.body.dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', code: 'Escape', keyCode: 27, bubbles: true }));
  setTimeout(() => { if (D.querySelector('[data-testid="stMainMenuPopover"]')) { const b = D.querySelector('[data-testid="stMainMenuButton"]'); if (b) b.click(); } }, 60);
}
if (!D.getElementById('pf-hide-menu')) {        // kept in the app's own page, so a rerun never shows the menu even for a moment
  const st = D.createElement('style'); st.id = 'pf-hide-menu';
  st.textContent = '[data-testid="stMainMenuPopover"], div:has(> [data-testid="stMainMenuPopover"]) { opacity: 0 !important; visibility: hidden !important; pointer-events: none !important; }' +
                   ' [data-testid="stMainMenu"], [data-testid="stToolbarActions"] { visibility: hidden !important; }';
  D.head.appendChild(st);
}
document.querySelectorAll('button').forEach(b => b.onclick = () => choose(b.dataset.t));
if (!P.__pfLogoHook) {                       // the logo resets ProFA and opens Start (installed once, in the app's own page)
  const s = D.createElement('script');
  s.textContent = "window.__pfLogoHook = 1; document.addEventListener('click', function (e) {" +
    " if (e.target.closest('[data-testid=stSidebarLogo], [data-testid=stHeaderLogo], [data-testid=stLogoLink], .stLogo')) {" +
    " var b = document.querySelector('.st-key-pf_reset button'); if (b) { e.preventDefault(); e.stopPropagation(); b.click(); } } }, true);";
  D.head.appendChild(s);
}
mark();
</script>"""


def theme_switch() -> None:
    """System / Light / Dark, applied through Streamlit's own theme menu so every widget follows and nothing reloads."""
    import streamlit.components.v1 as components
    p = palette()
    html_ = THEME_SWITCH
    for k, v in {'%MUTED%': p['muted'], '%LINE%': p['line'], '%PANEL%': p['panel'], '%INK%': p['ink'], '%SUNK%': p['sunk'],
                 '%COBALT%': p['cobalt']}.items():
        html_ = html_.replace(k, v)
    components.html(html_, height=70)
    st.button("Apply theme", key="pf_theme_rerun")              # hidden; the switch presses it so ProFA's own colours follow


def logo() -> None:
    dark = is_dark()
    st.logo(str(ASSETS / ('logo_dark.svg' if dark else 'logo_light.svg')),
            icon_image=str(ASSETS / ('mark_dark.svg' if dark else 'mark_light.svg')), size='large')


def esc(x) -> str:
    return html.escape(str(x))


def chips(items: Iterable[Tuple[str, object]]) -> str:
    parts = [f'<span class="pf-chip">{esc(k)} <b>{esc(v)}</b></span>' if k else f'<span class="pf-chip"><b>{esc(v)}</b></span>'
             for k, v in items if v not in (None, '', 'N/A')]
    return f'<div class="pf-chips">{"".join(parts)}</div>' if parts else ''


def page_header(title: str, lead: str = '', chip_items: Optional[Sequence[Tuple[str, object]]] = None,
                actions=None, rule: bool = True, below: str = ''):
    """Title and one sentence on the left; optional action buttons on the right (a callable drawing them)."""
    if actions:
        left, right = st.columns([3.2, 1.25], vertical_alignment="bottom")
    else:
        left, right = st.container(), None
    with left:
        st.markdown(f'<div class="pf-head"><h1>{esc(title)}</h1>' + (f'<p class="pf-lead">{esc(lead)}</p>' if lead else '')
                    + (chips(chip_items) if chip_items else '') + '</div>', unsafe_allow_html=True)
    if below:
        st.markdown(below, unsafe_allow_html=True)
    if right is not None:
        with right:
            actions()
    if rule:
        st.markdown('<hr class="pf-rule">', unsafe_allow_html=True)


def readout(cells: List[Tuple[str, object, Optional[str]]], kappa_labels: Sequence[str] = ()) -> None:
    """A strip of values divided by rules: (label, value, optional note)."""
    out = []
    for label, value, note in cells:
        cls = ' class="kappa"' if label in kappa_labels else ''
        out.append(f'<div{cls}><span>{esc(label)}</span><b>{esc(value)}</b>' + (f'<small>{esc(note)}</small>' if note else '') + '</div>')
    st.markdown(f'<div class="pf-readout">{"".join(out)}</div>', unsafe_allow_html=True)


def findings(items: List[str]) -> None:
    lis = ''.join(f'<li class="{"kappa" if ("κ" in h or "Cα" in h) else ""}">{esc(h)}</li>' for h in items)
    st.markdown(f'<ul class="pf-findings">{lis}</ul>', unsafe_allow_html=True)


_ACRONYMS = {'NMR', 'HIV', 'HIV-1', 'HIV-2', 'DNA', 'RNA', 'MRNA', 'TRNA', 'ATP', 'ADP', 'GTP', 'GDP', 'NAD', 'NADH', 'NADP',
             'NADPH', 'FAD', 'FMN', 'SARS', 'SARS-COV-2', 'COVID-19', 'MHC', 'TCR', 'EGFR', 'HLA', 'IGG', 'FAB', 'SH2', 'SH3',
             'PDZ', 'GFP', 'CAMP', 'EM', 'II', 'III', 'IV', 'VI', 'VII'}


def structure_card(info: dict) -> None:
    rows = [('Method', info.get('method')), ('Resolution', info.get('resolution')), ('Chains', info.get('chains')),
            ('Residues', info.get('residues')), ('Models', info.get('models')), ('Source', info.get('source'))]
    dl = ''.join(f'<dt>{esc(k)}</dt><dd>{esc(v)}</dd>' for k, v in rows if v not in (None, '', 'N/A'))
    t = (info.get('title') or '').strip()
    if t and t.upper() == t:                       # PDB titles are stored in capitals; show them in sentence case
        t = t[:1] + t[1:].lower()
        t = re.sub(r"[A-Za-z0-9'-]+", lambda m: m.group(0).upper() if (m.group(0).upper() in _ACRONYMS or
                   any(ch.isdigit() for ch in m.group(0))) else m.group(0), t)
    title = f'<div class="title">{esc(t)}</div>' if t else '<div class="title"></div>'
    st.markdown(f'<div class="pf-struct"><div class="id">{esc(info.get("id", ""))}</div>{title}<dl>{dl}</dl></div>',
                unsafe_allow_html=True)


def overlay_html(title: str = 'Reading the backbone', steps=None) -> str:
    steps = steps or ['Measuring every Cα angle', 'Ranking each one against 215,403 reference residues',
                      'Assigning helices and strands', 'Checking φ and ψ against MolProbity contours',
                      'Finding bonds, bridges and pockets', 'Shaking the structure with an elastic network']
    spans = ''.join(f'<span>{esc(t)}</span>' for t in steps)
    return f"""<div class="loading-overlay">
  <svg class="pf-arcmark" viewBox="0 0 120 90" aria-hidden="true">
    <line class="bond" x1="18" y1="72" x2="60" y2="18"/><line class="bond" x1="60" y1="18" x2="102" y2="72"/>
    <path class="arc" d="M 39.4 44.5 A 34 34 0 0 0 80.6 44.5"/>
    <circle class="atom" cx="18" cy="72" r="9"/><circle class="atom" cx="102" cy="72" r="9"/><circle class="mid" cx="60" cy="18" r="10"/>
  </svg>
  <div class="loading-text">{esc(title)}</div><div class="loading-subtext">{spans}</div></div>"""


def fingerprint(rows, flagged_keys=frozenset(), lo: float = 75.0, hi: float = 160.0) -> str:
    """The structure's kappa values left to right as a drawn line; unusual angles as rose dots; chain changes as ticks."""
    if not rows:
        return ''
    n = len(rows)
    w = 1000.0
    xs = [w * i / max(1, n - 1) for i in range(n)]
    y = lambda k: 54 - 50 * (min(hi, max(lo, k)) - lo) / (hi - lo)
    pts = ' '.join(f"{x:.1f},{y(r['kappa']):.1f}" for x, r in zip(xs, rows))
    band = f'<rect class="band" x="0" y="{y(100):.1f}" width="{w}" height="{y(86) - y(100):.1f}"/>'
    flags = ''.join(f'<circle class="flag" cx="{x:.1f}" cy="{y(r["kappa"]):.1f}" r="3.2"/>' for x, r in zip(xs, rows)
                    if (r['chain_id'], r['residue_id']) in flagged_keys)
    ticks = ''.join(f'<line class="brk" x1="{xs[i]:.1f}" x2="{xs[i]:.1f}" y1="0" y2="54"/>' for i in range(1, n)
                    if rows[i]['chain_id'] != rows[i - 1]['chain_id'])
    nf = len(flagged_keys)
    cap = (f"Angle fingerprint: all {n:,} Cα virtual bond angles in sequence order, from {lo:.0f}° (bottom) to {hi:.0f}°. "
           f"The shaded band is typical of helices" + (f"; rose dots mark the {nf} unusual angle{'s' if nf != 1 else ''}." if nf else "."))
    return (f'<figure class="pf-print"><svg viewBox="0 0 {w:.0f} 54" preserveAspectRatio="none" role="img" aria-label="{esc(cap)}">'
            f'{band}{ticks}<polyline class="trace" pathLength="1" points="{pts}"/>{flags}</svg><figcaption>{esc(cap)}</figcaption></figure>')


def how_to_read(*lines: str, title: str = 'How to read this') -> None:
    """A short note under a chart: what is plotted, how to read it, what to look for."""
    items = ''.join(f'<li>{x}</li>' for x in lines)
    st.markdown(f'<div class="pf-howto"><b>{esc(title)}</b><ul>{items}</ul></div>', unsafe_allow_html=True)


def legend(items: List[Tuple[str, str]]) -> str:
    return '<div class="pf-legend">' + ''.join(f'<span><i style="background:{c}"></i>{esc(l)}</span>' for l, c in items) + '</div>'
