"""The 3D viewer panel of the results workspace."""

from __future__ import annotations

import streamlit as st

from profa.ui import scene as sc
from profa.ui.viewer import mol_viewer, scene_for_download

SS_NAMES = {'H': 'Helix', 'E': 'Strand', 'C': 'Coil'}


def residue_list(results):
    return [{'chain_id': r['chain_id'], 'residue_id': r['residue_id'], 'residue_name': r['residue_name']}
            for r in results.get('secondary', {}).get('residues', [])] or \
           [{'chain_id': r['chain_id'], 'residue_id': r['residue_id'], 'residue_name': r['residue_name']}
            for r in results.get('ca_geometry', {}).get('rows', [])]


def legend_html(legend):
    from profa.ui.design import legend as _legend
    return _legend(legend)


def residue_card(results, key):
    """Everything ProFA knows about one residue."""
    ch, rid = key
    out = {}
    for r in results.get('ca_geometry', {}).get('rows', []):
        if (r['chain_id'], r['residue_id']) == key:
            out.update({'Residue': f"{ch}:{r['residue_name']}{rid}", 'κ (°)': f"{r['kappa']:.2f}",
                        'τ (°)': f"{r['tau']:.1f}" if r['tau'] is not None else '–',
                        'κ percentile': f"{r.get('kappa_percentile', float('nan')):.2f}", 'Flag': (r.get('flag') or 'typical').capitalize()})
    for r in results.get('secondary', {}).get('residues', []):
        if (r['chain_id'], r['residue_id']) == key:
            out.setdefault('Residue', f"{ch}:{r['residue_name']}{rid}")
            out['DSSP'] = f"{r['dssp']} ({SS_NAMES[r['ss3']]})"
    for r in results.get('ramachandran', {}).get('rows', []):
        if (r['chain_id'], r['residue_id']) == key:
            out['φ / ψ (°)'] = f"{r['phi']:.1f} / {r['psi']:.1f}"; out['Ramachandran'] = r['evaluation']
    s = results.get('surface', {})
    for r in (s.get('rows', []) if isinstance(s, dict) else []):
        if (r['chain_id'], r['residue_id']) == key and r['relative_sasa'] is not None:
            out['Relative SASA'] = f"{r['relative_sasa']:.2f}"
    q = results.get('quality', {})
    for r in (q.get('rows', []) if isinstance(q, dict) else []):
        if (r['chain_id'], r['residue_id']) == key:
            out['pLDDT' if q.get('predicted') else 'Cα B-factor'] = f"{r['ca_b']:.1f}"
    return out


def viewer_panel(loaded, results, dark: bool):
    residues = residue_list(results)
    if not residues:
        st.info("Nothing to draw: no protein residues.")
        return
    left, right = st.columns([1.15, 2.85], gap="medium")
    with left, st.container(border=True):
        st.markdown("##### Display")
        rep = st.selectbox("Representation", list(sc.REPRESENTATIONS), format_func=sc.REPRESENTATIONS.get, key="v_rep")
        schemes = list(sc.COLOUR_SCHEMES)
        default = schemes.index(st.session_state.get('v_scheme_default', 'kappa_percentile'))
        scheme = st.selectbox("Colour by", schemes, index=default, format_func=sc.COLOUR_SCHEMES.get, key="v_scheme")
        uniform = st.color_picker("Single colour", "#4e79a7", key="v_uniform") if scheme == 'uniform' else '#4e79a7'
        pocket_rank = 1
        pk = results.get('pockets', {})
        if scheme == 'pocket' and isinstance(pk, dict) and pk.get('pockets'):
            pocket_rank = st.selectbox("Pocket", [p['rank'] for p in pk['pockets']], key="v_pocket")
        size = st.slider("Size", 0.5, 2.0, 1.0, 0.1, key="v_size")
        st.divider()
        st.markdown("##### Cα virtual angles")
        n_small = st.slider("Smallest angles to label", 0, 20, 3, key="v_small")
        flagged = st.checkbox("Label unusual angles", value=False, key="v_flag")
        options = [None] + [(r['chain_id'], r['residue_id']) for r in residues]
        focus_now = st.session_state.get('focus_residue')
        idx = options.index(tuple(focus_now)) if focus_now and tuple(focus_now) in options else 0
        focus = st.selectbox("Focus on residue", options, index=idx, key="v_focus_box",
                             format_func=lambda k: 'None' if k is None else
                             f"{k[0]}:{next(r['residue_name'] for r in residues if (r['chain_id'], r['residue_id']) == k)}{k[1]}")
        st.session_state.focus_residue = focus
        st.divider()
        st.markdown("##### Scene")
        ligands = st.checkbox("Ligands and ions", value=True, key="v_lig")
        waters = st.checkbox("Waters", value=False, key="v_wat")
        surface = st.checkbox("Transparent surface", value=False, key="v_surf")
        opacity = st.slider("Surface opacity", 0.1, 0.9, 0.35, 0.05, key="v_op") if surface else 0.35
        pocket_pts = st.checkbox("Show pocket volume", value=False, key="v_pp") if scheme == 'pocket' else False
        bg = st.color_picker("Background", "#111318" if dark else "#ffffff", key="v_bg")
        height = st.slider("Viewer height", 400, 900, 600, 20, key="v_h")
    doc, legend = sc.build_scene(loaded.fmt, st.session_state.get('model_index', 0), residues, results,
                                 representation=rep, scheme=scheme, show_ligands=ligands, show_waters=waters,
                                 surface_overlay=surface, surface_opacity=opacity, label_smallest=n_small,
                                 label_flagged=flagged, focus=focus, background=bg, pocket_rank=pocket_rank,
                                 uniform=uniform, size_factor=size, show_pocket_points=pocket_pts)
    with right:
        keep = st.session_state.get('viewer_last_focus') == focus
        st.session_state.viewer_last_focus = focus
        event = mol_viewer(loaded.text, doc, height=height, dark=dark, keep_camera=keep,
                           file_name=f"{st.session_state.structure_id}_profa", key="profa_viewer")
        st.markdown(legend_html(legend), unsafe_allow_html=True)
        st.caption("Drag to rotate, scroll to zoom, right-drag to move. Click a residue to see its values. "
                   "Labelled arcs are Cα virtual bond angles κ at CA(i−1)–CA(i)–CA(i+1). Mol* (Sehnal et al. 2021), "
                   "scene in MolViewSpec.")
        if event and event.get('event') == 'click' and event.get('t') != st.session_state.get('last_click_t'):
            st.session_state.last_click_t = event.get('t')
            st.session_state.clicked_residue = (event['chain_id'], event['residue_id'])
        clicked = st.session_state.get('clicked_residue')
        if clicked:
            card = residue_card(results, tuple(clicked))
            if card:
                from profa.ui.design import readout
                st.markdown("##### Selected residue")
                readout([(k, v, None) for k, v in card.items()], kappa_labels=('κ (°)', 'κ percentile'))
                if st.button("Focus the view on this residue", key="focus_clicked", icon=":material/center_focus_strong:"):
                    st.session_state.focus_residue = tuple(clicked)
                    st.rerun()
        url = (f"https://files.rcsb.org/download/{st.session_state.structure_id}.cif"
               if getattr(loaded, 'source', '') == 'rcsb' else 'REPLACE_WITH_URL_OF_YOUR_STRUCTURE_FILE')
        st.download_button("Download the scene (.mvsj)", scene_for_download(doc, url), icon=":material/download:",
                           file_name=f"{st.session_state.structure_id}_scene.mvsj", mime="application/json",
                           help="Opens in the Mol* viewer at molstar.org/viewer (File > Open)")
