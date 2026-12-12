"""Report and Export tab."""

from __future__ import annotations

import streamlit as st

from profa.core.export import chain_pdb
from profa.report import builder
from profa.report.export import build_zip, excel_workbook
from profa.report.tables import all_tables

DEFAULT = ['summary', 'structure', 'ca_angles', 'secondary', 'ramachandran', 'interactions', 'surface', 'quality',
           'ligands', 'shape', 'sequence']


def render(results, loaded):
    sid = st.session_state.get('structure_id') or 'structure'
    left, right = st.columns([1.35, 1], gap="large")
    with left, st.container(border=True):
        st.markdown("##### PDF report")
        st.caption("A printable report of the sections you choose: key numbers first, then each section with a short note "
                   "on how to read it, its figures and its tables.")
        picked = st.pills("Sections (click one to leave it out or put it back)", list(builder.SECTIONS),
                          selection_mode="multi", default=DEFAULT, format_func=builder.SECTIONS.get, key="rep_sections")
        sections = [k for k in builder.SECTIONS if k in (picked or [])]
        title = st.text_input("Title", value=f"ProFA report: {sid}", key="rep_title")
        notes = st.text_area("Notes to include (optional)", key="rep_notes", height=76)
        b1, b2 = st.columns(2)
        if b1.button("Build the PDF", type="primary", key="rep_build", use_container_width=True, icon=":material/picture_as_pdf:",
                     disabled=not sections):
            with st.spinner("Building the PDF..."):
                data = builder.build_pdf(results, sections, title, notes)
                st.session_state.report_bytes = (data, f"{sid}_report.pdf", "application/pdf")
        rep = st.session_state.get('report_bytes')
        if rep:
            b2.download_button(f"Download {rep[1]}", rep[0], file_name=rep[1], mime=rep[2], use_container_width=True,
                               key="rep_dl", icon=":material/download:")
        else:
            b2.button("Download", disabled=True, use_container_width=True, key="rep_dl_off", icon=":material/download:")

    tables = all_tables(results)
    with right:
        with st.container(border=True):
            st.markdown("##### All tables")
            st.caption(f"{len(tables)} tables from this run in one Excel workbook, one sheet each.")
            st.download_button("Download the workbook", excel_workbook(tables), file_name=f"{sid}_all_tables.xlsx",
                               use_container_width=True, key="exp_xlsx", icon=":material/table_view:")
        with st.container(border=True):
            st.markdown("##### Everything in one ZIP")
            st.caption("Every table as CSV, the workbook, a summary, the 3D scene and, if chosen, the report and "
                       "one coordinate file per chain.")
            inc_report = st.checkbox("Include the PDF report", value=True, key="exp_rep")
            inc_chains = st.checkbox("Include one coordinate file per chain", value=True, key="exp_chains")
            z1 = z2 = st
            if z1.button("Prepare ZIP", use_container_width=True, key="exp_go", icon=":material/folder_zip:"):
                with st.spinner("Collecting files..."):
                    st.session_state.zip_bytes = _zip(results, loaded, sid, inc_report, inc_chains)
            if st.session_state.get('zip_bytes'):
                z2.download_button("Download", st.session_state.zip_bytes, file_name=f"{sid}_profa_results.zip",
                                   mime="application/zip", use_container_width=True, key="exp_zip", icon=":material/download:")
            else:
                z2.button("Download", disabled=True, use_container_width=True, key="exp_zip_off", icon=":material/download:")

def _zip(results, loaded, sid, inc_report, inc_chains):
    report = builder.build_pdf(results, DEFAULT, f"ProFA report: {sid}") if inc_report else None
    extra = {}
    if inc_chains and loaded is not None:
        for c in st.session_state.pdb_data.get('chains', []):
            try:
                content, ext = chain_pdb(loaded, st.session_state.pdb_data, c)
                extra[f"chains/{sid}_chain_{c['chain_id']}.{ext}"] = content.encode() if isinstance(content, str) else content
            except Exception:
                pass
    scene = None
    try:
        from profa.ui import scene as sc
        from profa.ui.viewer import scene_for_download
        from profa.ui.workspace_viewer import residue_list
        doc, _ = sc.build_scene(loaded.fmt, st.session_state.get('model_index', 0), residue_list(results), results,
                                scheme='kappa_percentile', label_smallest=10)
        url = f"https://files.rcsb.org/download/{sid}.cif" if getattr(loaded, 'source', '') == 'rcsb' else 'REPLACE_WITH_URL_OF_YOUR_STRUCTURE_FILE'
        scene = scene_for_download(doc, url)
    except Exception:
        pass
    return build_zip(results, sid, report, scene, extra)
