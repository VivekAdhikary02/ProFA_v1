import re
import streamlit as st
import pandas as pd
import plotly.graph_objects as go
import io
import logging

# Import custom modules
from profa import APP_NAME, APP_VERSION
from profa.analysis.angles import AngleAnalyzer
from profa.analysis.distances import DistanceAnalyzer
from profa.analysis.geometry import ATOM_SETS, StructuralAnalyzer
from profa.analysis.pipeline import structure_analyses
from profa.analysis.ca_geometry import load_reference
from profa.analysis.ramachandran import CLASS_LABELS as RAMA_CLASS_LABELS
from profa.ui import plots
from profa.ui.tables import render_table
from profa.ui import sections_v1, home, workspace_viewer, export_tab
from profa.analysis.sequence import (RESIDUE_CLASSES, RESIDUE_CLASS_LABELS,
                                     RESIDUE_CLASS_SHORT_LABELS, SequenceAnalyzer)
from profa.core.export import chain_pdb, hetatm_pdb, hetatm_records
from profa.core.structure_data import build_pdb_data
from profa.io.fetch import FetchError, fetch_alphafold_pae, fetch_by_id
from profa.analysis.quality import read_pae
from profa.io.loader import SUPPORTED_EXTENSIONS, StructureLoadError, load_structure
from profa.io.validation import setup_logging
from profa.ui import design, guide, hero, infographics

# Configure logging
setup_logging()
logger = logging.getLogger(__name__)

# Page configuration
st.set_page_config(
    page_title=APP_NAME,
    page_icon=str(design.ASSETS / "mark_light.svg"),
    layout="wide",
    initial_sidebar_state="expanded",
)

PAGES = {}
EXAMPLES = [
    ("1J7W", "Haemoglobin HbβYQ mutant", "4 chains, X-ray, the manuscript example"),
    ("1HSG", "HIV-1 protease with an inhibitor", "ligand site and pocket"),
    ("1CRN", "Crambin", "46 residues, 1.5 Å"),
    ("1D3Z", "Ubiquitin", "NMR ensemble of 10 models"),
    ("P69905", "Haemoglobin α", "AlphaFold DB model with PAE"),
]


def init_state():
    defaults = {'pdb_data': None, 'analysis_results': {}, 'structure_id': None, 'analysis_complete': False}
    for k, v in defaults.items():
        if k not in st.session_state:
            st.session_state[k] = v


def main():
    """Shell: theme layer, logo, sidebar navigation and the current page."""
    init_state()
    design.inject()
    plots.set_dark(design.is_dark())
    design.logo()
    nav = build_navigation()
    sidebar_panel()
    goto = st.session_state.pop('goto', None)
    if goto and goto in PAGES:
        st.switch_page(PAGES[goto])
    nav.run()


def build_navigation():
    PAGES.clear()
    PAGES['start'] = st.Page(page_start, title="Start", icon=":material/home:", url_path="start", default=True)
    PAGES['compare'] = st.Page(page_compare, title="Compare structures", icon=":material/compare_arrows:", url_path="compare")
    PAGES['batch'] = st.Page(page_batch, title="Batch summary", icon=":material/table_rows:", url_path="batch")
    PAGES['guide'] = st.Page(page_guide, title="Guide", icon=":material/menu_book:", url_path="guide")
    groups = {"": [PAGES['start'], PAGES['compare'], PAGES['batch'], PAGES['guide']]}
    if st.session_state.analysis_complete:
        loaded = st.session_state.get('loaded')
        items = [('overview', "Overview", ":material/dashboard:", page_overview),
                 ('viewer', "3D viewer", ":material/view_in_ar:", page_viewer),
                 ('angles', "Cα angles", ":material/change_history:", page_angles),
                 ('backbone', "Backbone", ":material/timeline:", page_backbone),
                 ('interactions', "Interactions", ":material/hub:", page_interactions),
                 ('surfaces', "Surfaces and interfaces", ":material/layers:", page_surfaces),
                 ('quality', "Quality and flexibility", ":material/verified:", page_quality),
                 ('ligands', "Ligands and pockets", ":material/science:", page_ligands),
                 ('geometry', "Geometry and distances", ":material/straighten:", page_geometry),
                 ('sequence', "Sequence", ":material/text_fields:", page_sequence)]
        if loaded is not None and loaded.model_count > 1:
            items.append(('ensemble', "Ensemble", ":material/stacked_line_chart:", page_ensemble))
        items.append(('report', "Report and export", ":material/description:", page_report))
        for key, title, icon, fn in items:
            PAGES[key] = st.Page(fn, title=title, icon=icon, url_path=key)
        groups[f"Results for {st.session_state.structure_id}"] = [PAGES[k] for k, *_ in items]
    return st.navigation(groups, position="sidebar", expanded=True)


def structure_facts():
    d = st.session_state.pdb_data or {}
    loaded = st.session_state.get('loaded')
    res = d.get('resolution')
    return {'id': st.session_state.structure_id, 'title': d.get('title') if d.get('title') not in (None, 'N/A') else '',
            'method': re.sub(r'\b(nmr|epr)\b', lambda m: m.group(1).upper(), (d.get('experimental_method') or '').capitalize()) or None,
            'resolution': f"{res} Å" if res not in (None, 'N/A', '') else None,
            'chains': len(d.get('chains', [])), 'residues': f"{d.get('total_residues', 0):,}",
            'models': loaded.model_count if loaded is not None and loaded.model_count > 1 else None,
            'source': {'rcsb': 'RCSB PDB', 'alphafold': 'AlphaFold DB', 'upload': 'Uploaded file',
                       'example': 'Example'}.get(getattr(loaded, 'source', ''), None)}


def sidebar_panel():
    with st.sidebar:
        st.button("Reset", key="pf_reset", on_click=reset_everything)   # hidden; pressed when the logo is clicked
        if st.session_state.pdb_data:
            design.structure_card(structure_facts())
            if st.button("Load another structure", icon=":material/upload_file:", use_container_width=True, key="sb_new"):
                reset_structure()
                st.session_state.goto = 'start'
                st.rerun()
        else:
            st.markdown('<div class="pf-struct pf-empty"><div class="id">No structure yet</div>'
                        '<ol><li><b>Load</b> one on the Start page, by ID, file or example</li>'
                        '<li><b>Check</b> the structure and options</li>'
                        '<li><b>Run</b>, and its results pages appear here</li></ol></div>', unsafe_allow_html=True)
        design.theme_switch()
        st.markdown(f'<div class="pf-foot">ProFA follows your system theme until you choose Light or Dark here.<br>'
                    f'{APP_NAME} {APP_VERSION}, MIT licence</div>', unsafe_allow_html=True)


def results_header(title, lead, actions=None):
    f = structure_facts()
    ca = st.session_state.analysis_results.get('ca_geometry', {})
    flagged = frozenset((r['chain_id'], r['residue_id']) for r in ca.get('flagged', []))
    design.page_header(title, lead, [(None, f['id']), ('', f['method']), ('Resolution', f['resolution']),
                                     ('Model', (st.session_state.get('model_index', 0) + 1) if f['models'] else None)],
                       actions=actions, below=design.fingerprint(ca.get('rows', []), flagged))


# ------------------------------------------------------------------ pages
def page_start():
    if st.session_state.pdb_data:
        setup_page()
    else:
        landing_page()


def landing_page():
    hero.render(design.is_dark())
    st.markdown("<div style='height:1.1rem'></div>", unsafe_allow_html=True)
    left, right = st.columns([1, 1.15], gap="large")
    with left:
        st.markdown("#### Start with a structure")
        st.caption("Fetch one by ID, upload your own file, or open an example. Analysis takes a few seconds.")
        load_panel()
    with right:
        st.markdown("#### Or watch one first")
        home.live_demo(design.is_dark())
    st.markdown("<div style='height:1.2rem'></div>", unsafe_allow_html=True)
    st.subheader("Play with κ")
    st.caption("Drag the middle atom. Tight angles live in helices, open ones in strands, and ProFA flags the ones that "
               "fall outside what high-quality proteins do for that residue.")
    home.angle_explainer(design.is_dark())
    st.subheader("Questions one run answers")
    home.capabilities()
    st.markdown('<div class="pf-foot" style="margin-top:1.6rem">Reference data: MolProbity Top8000 (Williams et al., '
                'Protein Sci 2018), CC BY 4.0, Richardson Lab, Duke University. 3D viewer: Mol* (Sehnal et al., '
                'Nucleic Acids Res 2021). Amino-acid models generated with RDKit. Fonts: Atkinson Hyperlegible Next and IBM Plex, SIL Open Font License.</div>',
                unsafe_allow_html=True)


def load_panel():
    with st.container(border=True):
        tab_fetch, tab_upload, tab_examples = st.tabs(["Fetch by ID", "Upload a file", "Examples"])
        with tab_fetch:
            with st.form("fetch_form", border=False):
                c1, c2 = st.columns([2.2, 1], vertical_alignment="bottom")
                identifier = c1.text_input("PDB ID or UniProt accession", placeholder="1J7W or P69905")
                submitted = c2.form_submit_button("Fetch", type="primary", use_container_width=True)
            st.caption("A four-character PDB ID downloads from the RCSB PDB; a UniProt accession opens the AlphaFold DB "
                       "model and its predicted aligned error.")
            if submitted and identifier.strip():
                fetch_and_store(identifier.strip())
        with tab_upload:
            uploaded_file = st.file_uploader("PDB or mmCIF file", type=SUPPORTED_EXTENSIONS,
                                             help="Legacy PDB and PDBx/mmCIF, plain or gzip-compressed (.gz).")
            if uploaded_file and store_structure(uploaded_file.getvalue(), uploaded_file.name, "upload"):
                st.rerun()
        with tab_examples:
            for ident, name, note in EXAMPLES:
                c1, c2 = st.columns([3.2, 1], vertical_alignment="center")
                c1.markdown(f"**{ident}** {name}  \n<span style='color:var(--pf-muted);font-size:0.86rem'>{note}</span>",
                            unsafe_allow_html=True)
                if c2.button("Open", key=f"example_{ident}", use_container_width=True):
                    fetch_and_store(ident)


def setup_page():
    loaded = st.session_state.loaded
    d = st.session_state.pdb_data
    f = structure_facts()

    def actions():
        if st.session_state.analysis_complete:
            st.page_link(PAGES['overview'], label="Open the results", icon=":material/dashboard:")
    design.page_header(f"{f['id']} is loaded",
                       "Check what came in, adjust the options if you like, and run. Every analysis runs in one go, "
                       "usually in a few seconds.",
                       [('File', loaded.name), ('Format', 'mmCIF' if loaded.fmt == 'mmcif' else 'PDB'),
                        ('Models', loaded.model_count)], actions=actions)
    left, right = st.columns([1.35, 1], gap="large")
    with left:
        st.markdown("##### Structure")
        design.readout([("Chains", f['chains'], None), ("Residues", f['residues'], None),
                        ("Atoms", f"{d.get('total_atoms', 0):,}", None), ("Method", f['method'] or '–', None),
                        ("Resolution", f['resolution'] or '–', None)])
        if d.get('chains'):
            render_table(pd.DataFrame([{'Chain': c['chain_id'], 'Type': c.get('chain_type', 'Protein'), 'Length': c['length'],
                                        'First residue': c['first_residue'], 'Last residue': c['last_residue']}
                                       for c in d['chains']]), max_height=320)
    with right:
        with st.container(border=True):
            st.markdown("##### Options")
            if loaded.model_count > 1:
                st.session_state.model_index = st.selectbox(
                    "Model to analyse", list(range(loaded.model_count)), format_func=lambda i: f"Model {i + 1}",
                    index=st.session_state.get('model_index', 0),
                    help="The Ensemble page compares all models whichever one you choose here.")
            st.session_state.flag_low = st.select_slider(
                "Flag Cα angles outside this percentile range", options=[0.1, 0.5, 1.0, 2.5, 5.0],
                value=st.session_state.get('flag_low', 0.5), format_func=lambda v: f"{v:g}–{100 - v:g}",
                help="Compared with residues of the same type and secondary structure in the Top8000 reference.")
            st.session_state.atom_set = st.selectbox(
                "Atoms for radius of gyration and hull area", list(ATOM_SETS), format_func=lambda k: ATOM_SETS[k],
                index=list(ATOM_SETS).index(st.session_state.get('atom_set', 'all')))
            st.session_state.skip_chain_breaks = st.checkbox(
                "Skip angles across chain breaks", value=st.session_state.get('skip_chain_breaks', True),
                help="A break is a missing peptide bond: C–N above 2.5 Å, or Cα–Cα above 4.5 Å for Cα-only models.")
            st.session_state.include_hoh = st.checkbox(
                "Include water in the HETATM tables", value=st.session_state.get('include_hoh', True))
            label = "Run the analysis again" if st.session_state.analysis_complete else "Run the analysis"
            if st.button(label, type="primary", use_container_width=True, icon=":material/play_arrow:"):
                run_comprehensive_analysis()
    infographics.run_map()


def page_compare():
    design.page_header("Compare two structures",
                       "Two states of a protein, or two related proteins: see how well they superpose and exactly where "
                       "the backbone bends differently.")
    sections_v1.compare_view(load_any)


def page_batch():
    design.page_header("Batch summary", "Line up any number of structures side by side: one row of key values each, ready "
                       "to sort or download.")
    sections_v1.batch_view(load_any)


def page_guide():
    design.page_header("Guide", "Everything ProFA does, page by page: how to load a structure, read the results and export them.")
    guide.render()


def page_overview():
    results = st.session_state.analysis_results

    def actions():
        st.page_link(PAGES['viewer'], label="Open the 3D viewer", icon=":material/view_in_ar:")
        st.page_link(PAGES['report'], label="Build a report", icon=":material/description:")
    results_header("Overview", "The headline numbers, and the residues worth a second look.", actions)
    sections_v1.display_overview(results, st.session_state.get('loaded'))
    if 'basic_info' in results:
        display_basic_info(results['basic_info'])


def page_viewer():
    results_header("3D viewer", "Paint the structure with any result, draw its tightest angles on the atoms, and click "
                                "any residue to read it.")
    workspace_viewer.viewer_panel(st.session_state.loaded, st.session_state.analysis_results, design.is_dark())


def page_angles():
    r = st.session_state.analysis_results
    results_header("Cα angles", "Every bend in the backbone, how tight it is, and how it compares with what "
                                "high-quality proteins do.")
    if 'bond_angles' in r:
        display_bond_angle_analysis(r['bond_angles'])
    if 'ca_geometry' in r:
        display_ca_geometry(r['ca_geometry'], r.get('secondary', {}))


def page_backbone():
    r = st.session_state.analysis_results
    results_header("Backbone", "Helices, strands and turns, and whether every φ and ψ sits where real proteins put them.")
    if 'secondary' in r:
        display_secondary_structure(r['secondary'])
    if 'ramachandran' in r:
        display_ramachandran(r['ramachandran'])


def page_interactions():
    results_header("Interactions", "The bonds, bridges and stacks that hold the fold together.")
    if 'interactions' in st.session_state.analysis_results:
        sections_v1.display_interactions(st.session_state.analysis_results['interactions'])


def page_surfaces():
    r = st.session_state.analysis_results
    results_header("Surfaces and interfaces", "What faces the solvent, what is buried, and where chains hold on to each other.")
    if 'contacts' in r:
        display_surface_contacts(r.get('surface', {}), r['contacts'])
    if 'interfaces' in r:
        sections_v1.display_interfaces(r['interfaces'])


def page_quality():
    r = st.session_state.analysis_results
    results_header("Quality and flexibility", "How much to trust each residue, and which parts of the structure are built to move.")
    if 'quality' in r:
        sections_v1.display_quality(r['quality'], r.get('cbeta'), r.get('gnm'), r.get('anm'), st.session_state.loaded)


def page_ligands():
    r = st.session_state.analysis_results
    results_header("Ligands and pockets", "Who binds where, how deeply, and which pockets are still empty.")
    if 'ligands' in r:
        sections_v1.display_ligands_pockets(r['ligands'], r.get('pockets'))
    if st.session_state.get('hetatm_data'):
        display_hetatom_analysis()


def page_geometry():
    r = st.session_state.analysis_results
    results_header("Geometry and distances", "How big, how round and how compact the structure is, and how far apart its residues sit.")
    if 'geometry' in r:
        display_geometric_analysis(r['geometry'])
    if 'shape' in r:
        sections_v1.display_shape(r['shape'])
    if 'distances' in r:
        display_distance_analysis(r['distances'])


def page_sequence():
    r = st.session_state.analysis_results
    results_header("Sequence", "What the chains are made of, and how that sets their charge, mass and stability.")
    seqs = (r.get('sequences') or {}).get('sequences', [])
    if seqs:
        dep = [q for q in seqs if q.get('deposited')]
        modelled = sum(q['modelled'] for q in seqs); analysed = sum(q['length'] for q in seqs)
        mods = [m for q in seqs for m in q.get('modified_residues', [])]
        design.readout([
            ("Sequence analysed", 'Deposited' if len(dep) == len(seqs) else ('Mixed' if dep else 'Modelled'),
             'SEQRES / entity_poly' if dep else 'no sequence in the file'),
            ("Residues in the sequence", f"{analysed:,}", f"{len(seqs)} chain{'s' if len(seqs) != 1 else ''}"),
            ("Residues modelled", f"{modelled:,}", f"{100 * modelled / analysed:.0f}% of the sequence" if analysed else None),
            ("Modified residues", f"{len(mods)}", ', '.join(sorted({m[:3] for m in mods})) if mods else 'none'),
        ])
        st.caption("Mass, pI, composition and the ProtParam values below use the deposited sequence of each chain when the "
                   "file has one (as ExPASy ProtParam would for that sequence), so residues too disordered to model still "
                   "count. Modified amino acids count as their parent (selenomethionine as Met). The modelled-only values are "
                   "in the chain table.")
    if 'sequences' in r:
        display_sequence_analysis(r['sequences'])
    if 'physicochemical' in r:
        display_physicochemical_analysis(r['physicochemical'])
        if 'sequences' in r:
            sections_v1.display_sequence_extras(r['sequences'])


def page_ensemble():
    results_header("Ensemble", "Where the models agree, where they wander, and how much the angles move with them.")
    sections_v1.display_ensemble(st.session_state.loaded)


def page_report():
    results_header("Report and export", "Turn this run into a report you can send, or take every table and file with you.")
    export_tab.render(st.session_state.analysis_results, st.session_state.loaded)


def store_structure(data: bytes, name: str, source: str):
    """Parse a structure and keep it in the session; returns True on success."""
    try:
        with st.spinner(f"Reading {name}..."):
            loaded = load_structure(data, name, source)
            pdb_data = build_pdb_data(loaded, 0)
    except StructureLoadError as exc:
        st.error(f"Could not read {name}: {exc}")
        return False
    if not pdb_data.get('chains'):
        st.error("No protein or nucleic-acid chain with standard residues was found in this file.")
        return False
    st.session_state.loaded = loaded
    st.session_state.pdb_data = pdb_data
    st.session_state.pae_matrix = None
    st.session_state.structure_id = pdb_data.get('structure_id', 'Unknown')
    st.session_state.model_index = 0
    st.session_state.file_uploaded = True
    logger.info(f"Loaded {name} ({loaded.fmt}, {loaded.model_count} models) from {source}")
    return True


def load_any(identifier, upload):
    """A LoadedStructure from an ID (PDB or UniProt) or an uploaded file; None when neither is given."""
    if upload is not None:
        return load_structure(upload.getvalue(), upload.name, "upload")
    if identifier and identifier.strip():
        data, name, source = fetch_by_id(identifier.strip())
        return load_structure(data, name, source)
    return None


def fetch_and_store(identifier: str):
    try:
        with st.spinner(f"Downloading {identifier}..."):
            data, name, source = fetch_by_id(identifier)
    except FetchError as exc:
        st.error(str(exc))
        return
    if store_structure(data, name, source):
        if source == 'alphafold':
            try:
                st.session_state.pae_matrix = read_pae(fetch_alphafold_pae(identifier))
            except Exception as exc:                      # PAE is optional
                logger.warning(f"PAE not fetched for {identifier}: {exc}")
        st.rerun()


def analyze_physicochemical_properties(sequence_analyzer, pdb_data):
    """Analyze physicochemical properties of all protein chains"""
    try:
        sequences = sequence_analyzer.extract_sequences(pdb_data, st.session_state.get('loaded'))
        
        if not sequences:
            return {'error': 'No protein sequences found'}
        
        # Composition and residue classes over all chains; molecular weight and
        # isoelectric point are computed chain by chain (see SequenceAnalyzer)
        return sequence_analyzer.analyze_physicochemical([seq['analysed'] for seq in sequences])
        
    except Exception as e:
        logger.error(f"Physicochemical analysis failed: {str(e)}")
        return {'error': str(e)}

def run_comprehensive_analysis():
    """Run all required analyses with full-screen loading"""
    try:
        # Show full-screen loading overlay
        loading_placeholder = st.empty()
        
        with loading_placeholder.container():
            st.markdown(design.overlay_html(), unsafe_allow_html=True)

        results = {}
        
        # Initialize analyzers
        structural_analyzer = StructuralAnalyzer()
        angle_analyzer = AngleAnalyzer()
        sequence_analyzer = SequenceAnalyzer()
        distance_analyzer = DistanceAnalyzer()
        
        # Build the structure data for the chosen model
        model_index = st.session_state.get('model_index', 0)
        st.session_state.pdb_data = build_pdb_data(st.session_state.loaded, model_index)
        hetatm_info = hetatm_records(st.session_state.loaded, st.session_state.pdb_data)
        st.session_state.hetatm_data = hetatm_info if hetatm_info['has_hetatoms'] else None

        # 1. Basic Structure Information
        basic_info = get_basic_structure_info(st.session_state.pdb_data)
        results['basic_info'] = basic_info
        
        # 2. Geometric Analysis
        geom_results = structural_analyzer.analyze_geometry(st.session_state.pdb_data,
                                                            st.session_state.get('atom_set', 'all'))
        results['geometry'] = geom_results
        
        # 3. Bond Angle Analysis
        bond_results = angle_analyzer.calculate_bond_angles(
            st.session_state.pdb_data, skip_chain_breaks=st.session_state.get('skip_chain_breaks', True))
        results['bond_angles'] = bond_results
        
        # 4. Sequence Extraction
        sequence_results = sequence_analyzer.extract_sequences(st.session_state.pdb_data, st.session_state.get('loaded'))
        results['sequences'] = {'sequences': sequence_results}
        
        # 5. Distance Analysis
        distance_results = distance_analyzer.calculate_ca_distances(st.session_state.pdb_data)
        results['distances'] = distance_results
        
        # 6. Physicochemical Properties
        physichem_results = analyze_physicochemical_properties(sequence_analyzer, st.session_state.pdb_data)
        results['physicochemical'] = physichem_results

        # 7. Secondary structure, C-alpha virtual geometry, Ramachandran, surface and contacts
        low = st.session_state.get('flag_low', 0.5)
        results.update(structure_analyses(st.session_state.loaded, st.session_state.pdb_data, model_index,
                                          flag_low=low, flag_high=100 - low))
        
        # Store results and mark complete
        st.session_state.analysis_results = results
        st.session_state.analysis_complete = True
        
        # Clear loading overlay and show results
        loading_placeholder.empty()
        st.session_state.goto = 'overview'
        st.rerun()
        
    except Exception as e:
        # Clear loading overlay on error
        if 'loading_placeholder' in locals():
            loading_placeholder.empty()
        st.error(f"Analysis failed: {str(e)}")
        logger.error(f"Comprehensive analysis error: {str(e)}")

def get_basic_structure_info(pdb_data):
    """Extract basic structure information"""
    return {
        'structure_id': pdb_data.get('structure_id', 'Unknown'),
        'resolution': pdb_data.get('resolution') if pdb_data.get('resolution') is not None else 'N/A',
        'experimental_method': pdb_data.get('experimental_method', 'Unknown'),
        'total_chains': len(pdb_data.get('chains', [])),
        'total_residues': pdb_data.get('total_residues', 0),
        'total_atoms': pdb_data.get('total_atoms', 0),
        'model_count': pdb_data.get('model_count', 1),
        'model_index': pdb_data.get('model_index', 0),
        'source_format': pdb_data.get('source_format', 'pdb'),
        'chain_details': pdb_data.get('chains', [])
    }

def reset_everything():
    """The logo: forget the structure, comparisons, batch results and widget values, and open Start."""
    for key in list(st.session_state.keys()):
        del st.session_state[key]
    init_state()
    st.session_state.goto = 'start'


def reset_structure():
    st.session_state.pdb_data = None
    st.session_state.analysis_results = {}
    st.session_state.analysis_complete = False
    st.session_state.structure_id = None
    for key in ('hetatm_data', 'loaded', 'include_hoh', 'model_index', 'atom_set', 'pae_matrix', 'focus_residue',
                'clicked_residue', 'ensemble_key', 'ensemble_result', 'skip_chain_breaks',
                'show_chain_hetatom_downloads', 'file_uploaded', 'report_bytes', 'zip_bytes'):
        if key in st.session_state:
            del st.session_state[key]


def display_basic_info(basic_info):
    """Chains of the structure and the model analysed."""
    if basic_info.get('model_count', 1) > 1:
        st.info(f"The file contains {basic_info['model_count']} models; these results are for "
                f"model {basic_info.get('model_index', 0) + 1}. The Ensemble page compares all of them.")
    if basic_info['chain_details']:
        st.subheader("Chains")
        chain_df = pd.DataFrame([
            {
                'Chain': chain['chain_id'],
                'Type': chain.get('chain_type', 'Protein'),
                'Length': chain['length'],
                'First residue': chain['first_residue'],
                'Last residue': chain['last_residue'],
            }
            for chain in basic_info['chain_details']
        ])
        render_table(chain_df)


def display_geometric_analysis(geometry):
    """Display geometric analysis results"""
    st.subheader("Geometric analysis")
    
    if 'error' in geometry:
        st.error(f"Geometric analysis failed: {geometry['error']}")
        return
    
    col1, col2 = st.columns(2)
    with col1:
        st.metric("Radius of gyration (Å)", f"{geometry['radius_of_gyration']:.2f}")
    with col2:
        st.metric("Convex-hull surface area (Å²)", f"{geometry['surface_area']:,.2f}")
    
    st.caption(f"Atoms used: {geometry.get('atom_set_label', 'All atoms')} ({geometry.get('atom_count', 0):,} atoms).")
    if geometry.get('surface_area_method') != 'convex hull':
        st.caption("A convex hull could not be constructed; the surface area is the atom-count approximation.")

def display_bond_angle_analysis(bond_angles):
    """Display bond angle analysis with all angles and smallest 10"""
    st.subheader("Bond angle analysis")
    
    if 'error' in bond_angles:
        st.error(f"Bond angle analysis failed: {bond_angles['error']}")
        return
    
    # Display statistics
    if bond_angles.get('angle_statistics'):
        stats = bond_angles['angle_statistics']
        col1, col2, col3, col4 = st.columns(4)
        
        with col1:
            st.metric("Total angles", f"{stats['total_angles']:,}")
            st.metric("Mean angle", f"{stats['mean_angle']:.2f}°")
        with col2:
            st.metric("Median angle", f"{stats['median_angle']:.2f}°")
            st.metric("Std deviation", f"{stats['std_angle']:.2f}°")
        with col3:
            st.metric("Min angle", f"{stats['min_angle']:.2f}°")
            st.metric("Max angle", f"{stats['max_angle']:.2f}°")
        with col4:
            st.metric("Q25", f"{stats['q25']:.2f}°")
            st.metric("Q75", f"{stats['q75']:.2f}°")
    
    breaks = bond_angles.get('chain_breaks', [])
    if breaks:
        verb = "skipped" if bond_angles.get('skip_chain_breaks', True) else "included"
        st.warning(f"{len(breaks)} chain break{'s' if len(breaks) != 1 else ''} detected; "
                   f"{bond_angles.get('skipped_angles', 0)} angle(s) across them {verb}.")
        render_table(pd.DataFrame([{
            'Chain': b['chain_id'], 'After residue': b['after_residue'], 'Before residue': b['before_residue'],
            'Cα–Cα (Å)': b['ca_ca_distance'],
            'C–N (Å)': b['c_n_distance'] if b['c_n_distance'] is not None else float('nan')}
            for b in breaks]), formats={'Cα–Cα (Å)': "{:.2f}", 'C–N (Å)': "{:.2f}"})
    else:
        st.caption("No chain breaks detected.")

    # Display all calculated angles in an expandable section
    if bond_angles.get('all_angles'):
        with st.expander("View all calculated bond angles", expanded=False):
            all_angles_df = pd.DataFrame([
                {
                    'Chain': angle['chain_id'],
                    'Residue ID': angle['residue_center'],
                    'Residue name': angle['residue_name'],
                    'Bond angle (°)': round(angle['complementary_angle'], 2),
                    'Raw angle (°)': round(angle['angle'], 2)
                }
                for angle in bond_angles['all_angles']
            ])
            st.caption("Bond Angle = 180° − Raw Angle, where Raw Angle is the angle between successive Cα–Cα vectors.")
            render_table(all_angles_df, formats={'Bond angle (°)': "{:.2f}", 'Raw angle (°)': "{:.2f}"},
                         max_height=420)
            
            # Download button for all angles
            csv_data = all_angles_df.to_csv(index=False)
            st.download_button(
                label="Download All Bond Angles (CSV)",
                data=csv_data,
                file_name=f"{st.session_state.structure_id}_bond_angles.csv",
                mime="text/csv"
            )
    
    # Display smallest 10 angles
    if bond_angles.get('smallest_angles'):
        st.subheader("Ten smallest bond angles")
        ca_rows = {(r['chain_id'], r['residue_id']): r
                   for r in st.session_state.analysis_results.get('ca_geometry', {}).get('rows', [])}
        records = []
        for rank, angle in enumerate(bond_angles['smallest_angles'][:10], start=1):
            ref = ca_rows.get((angle['chain_id'], str(angle['residue_center'])), {})
            records.append({
                'Rank': rank,
                'Chain': angle['chain_id'],
                'Residue ID': angle['residue_center'],
                'Residue name': angle['residue_name'],
                'Bond angle (°)': angle['complementary_angle'],
                'Secondary structure': {'H': 'Helix', 'E': 'Strand', 'C': 'Coil'}.get(ref.get('ss3'), '–'),
                'Reference percentile': ref.get('kappa_percentile', float('nan')),
                'Flag': (ref.get('flag') or '–').capitalize(),
            })
        smallest_df = pd.DataFrame(records)
        render_table(smallest_df, formats={'Bond angle (°)': "{:.2f}", 'Reference percentile': "{:.2f}"})
        st.caption("Reference percentile: where this angle falls among residues of the same type and "
                   "secondary structure in high-quality structures (MolProbity Top8000).")

SS_NAMES = {'H': 'Helix', 'E': 'Strand', 'C': 'Coil'}


def display_ca_geometry(ca, secondary):
    """C-alpha virtual bond angle (kappa) and torsion (tau) with reference percentiles."""
    st.subheader("Cα virtual geometry")
    rows = ca.get('rows', [])
    if not rows:
        st.info("No Cα virtual bond angles could be computed.")
        return
    ref = ca.get('reference')
    flagged = ca.get('flagged', [])
    c1, c2, c3, c4 = st.columns(4)
    c1.metric("Residues with κ", f"{len(rows):,}")
    c2.metric("With τ", f"{sum(r['tau'] is not None for r in rows):,}")
    c3.metric("Unusual angles", f"{len(flagged):,}")
    c4.metric("Unusual (%)", f"{100 * len(flagged) / len(rows):.1f}")
    if ref:
        st.caption(f"κ is the Cα virtual bond angle at a residue (the Bond Angle above); τ is the Cα virtual "
                   f"torsion over four residues. Reference: {ref['chains_used']:,} chains, {ref['residues']:,} "
                   f"residues of the MolProbity Top8000 set (Williams et al. 2018, CC BY 4.0, Richardson Lab). "
                   f"Angles below the {ca['low']:g}th or above the {ca['high']:g}th percentile for their residue "
                   f"type and secondary structure are flagged.")
    chains = sorted({r['chain_id'] for r in rows})
    tab_profile, tab_map, tab_flags = st.tabs(["Angle profile", "κ–τ map", "Unusual angles"])
    with tab_profile:
        chain = st.selectbox("Chain", chains, key="ca_profile_chain") if len(chains) > 1 else chains[0]
        ev = plots.show(plots.angle_profile(ca, chain), use_container_width=True, on_select="rerun",
                             selection_mode="points", key="angle_profile_plot")
        pts = (ev or {}).get('selection', {}).get('points', []) if isinstance(ev, dict) or hasattr(ev, 'get') else []
        if pts and pts[0].get('x') is not None:
            st.session_state.focus_residue = (chain, str(pts[0]['x']))
            st.success(f"Residue {chain}:{pts[0]['x']} is now the focus in the 3D Viewer tab.")
        design.how_to_read(
            "Each point is one residue's <b>κ</b>, the angle at its Cα between the Cα atoms of its two neighbours, in "
            "sequence order. The strip under the plot shows DSSP secondary structure: orange helix, blue strand, grey coil.",
            "Helices hold κ near 91° and extended strands near 120°, so the line steps up and down with the fold.",
            "Diamonds mark angles outside the 0.5–99.5 percentile range of high-quality structures for that residue type and "
            "secondary structure: purple compressed, amber extended, teal a rare combination of κ and τ.",
            "Click a point to make that residue the focus of the 3D viewer.")
    with tab_map:
        ev = plots.show(plots.kappa_tau_map(ca, load_reference()), use_container_width=True, on_select="rerun",
                             selection_mode="points", key="kappa_tau_plot")
        pts = (ev or {}).get('selection', {}).get('points', []) if isinstance(ev, dict) or hasattr(ev, 'get') else []
        if pts and pts[0].get('text'):
            ch_, _, rid_ = pts[0]['text'].split(' ')
            st.session_state.focus_residue = (ch_, rid_)
            st.success(f"Residue {ch_}:{rid_} is now the focus in the 3D Viewer tab.")
        design.how_to_read(
            "Each dot is a residue placed by its κ (up) and its Cα virtual torsion <b>τ</b> through four consecutive Cα "
            "atoms (across). Dots are coloured by secondary structure.",
            "The shading is where 215,403 residues of high-quality structures fall: darkest holds 50% of them, then 90%, "
            "then 99.5%. Unshaded space is rare.",
            "α-helices cluster near τ = 50°, κ = 91°; β-strands spread along τ near ±180° with κ about 120°.",
            "A dot outside the shading is worth checking in the 3D viewer and the electron density. Click one to focus it.")
    with tab_flags:
        if flagged:
            render_table(pd.DataFrame([{
                'Chain': r['chain_id'], 'Residue ID': r['residue_id'], 'Residue name': r['residue_name'],
                'κ (°)': r['kappa'], 'τ (°)': r['tau'] if r['tau'] is not None else float('nan'),
                'Secondary structure': SS_NAMES.get(r.get('ss3'), '–'),
                'Percentile': r.get('kappa_percentile', float('nan')), 'Flag': r['flag'].capitalize()}
                for r in flagged]), formats={'κ (°)': "{:.2f}", 'τ (°)': "{:.1f}", 'Percentile': "{:.2f}"},
                max_height=380)
        else:
            st.success("No unusual Cα virtual angles.")
    table = pd.DataFrame([{
        'Chain': r['chain_id'], 'Residue ID': r['residue_id'], 'Residue name': r['residue_name'],
        'kappa_deg': round(r['kappa'], 3), 'tau_deg': None if r['tau'] is None else round(r['tau'], 3),
        'ss3': r.get('ss3'), 'reference_group': r.get('reference_group'),
        'kappa_percentile': r.get('kappa_percentile'), 'flag': r.get('flag')} for r in rows])
    st.download_button("Download Cα virtual geometry (CSV)", table.to_csv(index=False),
                       file_name=f"{st.session_state.structure_id}_ca_geometry.csv", mime="text/csv")


def display_secondary_structure(ss):
    st.subheader("Secondary structure")
    res = ss.get('residues', [])
    if not res:
        st.info("Secondary structure needs residues with complete backbones (N, CA, C, O).")
        return
    f = ss['fractions']
    c1, c2, c3 = st.columns(3)
    c1.metric("Helix", f"{100 * f['H']:.1f}%")
    c2.metric("Strand", f"{100 * f['E']:.1f}%")
    c3.metric("Coil", f"{100 * f['C']:.1f}%")
    st.caption("DSSP algorithm (Kabsch and Sander 1983), implemented in ProFA. Helix = H, G, I; "
               "strand = E, B; coil = T, S and unassigned.")
    with st.expander("DSSP string by chain", expanded=False):
        for chain in sorted({r['chain_id'] for r in res}):
            text = ''.join(r['dssp'] for r in res if r['chain_id'] == chain)
            st.markdown(f"**Chain {chain}**")
            st.code('\n'.join(text[i:i + 60] for i in range(0, len(text), 60)), language=None)
    df = pd.DataFrame([{'Chain': r['chain_id'], 'Residue ID': r['residue_id'], 'Residue name': r['residue_name'],
                        'DSSP': r['dssp'], 'Three-state': r['ss3']} for r in res])
    st.download_button("Download secondary structure (CSV)", df.to_csv(index=False),
                       file_name=f"{st.session_state.structure_id}_secondary_structure.csv", mime="text/csv")


def display_ramachandran(rama):
    st.subheader("Ramachandran validation")
    if not rama.get('n'):
        st.info("No residues with both φ and ψ.")
        return
    p = rama['percent']
    c1, c2, c3, c4 = st.columns(4)
    c1.metric("Residues", f"{rama['n']:,}")
    c2.metric("Favoured", f"{p['Favoured']:.1f}%")
    c3.metric("Allowed", f"{p['Allowed']:.1f}%")
    c4.metric("Outliers", f"{p['Outlier']:.2f}%")
    st.caption("Contours and cut-offs of MolProbity (Top8000, Williams et al. 2018, CC BY 4.0, Richardson Lab): "
               "favoured ≥ 2%; outlier below 0.05% (general) or 0.1–0.2% (other classes).")
    classes = [c for c in RAMA_CLASS_LABELS if any(r['rama_class'] == c for r in rama['rows'])]
    cols = st.columns(2)
    for k, cls in enumerate(classes):
        with cols[k % 2]:
            plots.show(plots.ramachandran_plot(rama, cls), use_container_width=True)
    design.how_to_read(
        "Each dot is one residue's backbone torsions <b>φ</b> (across) and <b>ψ</b> (up). Residues are split into six classes "
        "(general, glycine, Ile/Val, pre-proline, trans- and cis-proline) because each has its own allowed shapes.",
        "The darker contour is <b>favoured</b> (the densest 98% of the Top8000 reference); the lighter one is <b>allowed</b> "
        "(99.95% for general residues, 99.9% or 99.8% for the others).",
        "Red crosses are <b>outliers</b>. A good structure has more than 98% favoured and under 0.2% outliers; check each "
        "outlier against the density map before trusting it, unless it is a known strained residue at a functional site.")
    if rama['outliers']:
        st.markdown("**Outliers**")
        render_table(pd.DataFrame([{'Chain': r['chain_id'], 'Residue ID': r['residue_id'],
                                    'Residue name': r['residue_name'], 'φ (°)': r['phi'], 'ψ (°)': r['psi'],
                                    'Class': RAMA_CLASS_LABELS[r['rama_class']]} for r in rama['outliers']]),
                     formats={'φ (°)': "{:.1f}", 'ψ (°)': "{:.1f}"})
    if rama['cis_peptides']:
        st.caption(f"Cis peptides: " + ", ".join(f"{c['chain_id']} {c['residue_name']}{c['residue_id']} "
                                                 f"(ω {c['omega']:.0f}°)" for c in rama['cis_peptides']))
    df = pd.DataFrame([{k: r[k] for k in ('chain_id', 'residue_id', 'residue_name', 'phi', 'psi', 'omega',
                                          'rama_class', 'contour', 'evaluation')} for r in rama['rows']])
    st.download_button("Download Ramachandran table (CSV)", df.to_csv(index=False),
                       file_name=f"{st.session_state.structure_id}_ramachandran.csv", mime="text/csv")


def display_surface_contacts(surface, contacts_res):
    st.subheader("Surface and contacts")
    if surface and 'error' not in surface:
        c1, c2, c3, c4 = st.columns(4)
        c1.metric("Total SASA", f"{surface['total']:,.0f} Å²")
        c2.metric("Polar", f"{surface['polar']:,.0f} Å²")
        c3.metric("Apolar", f"{surface['apolar']:,.0f} Å²")
        c4.metric("Buried residues", f"{100 * surface['buried_fraction']:.1f}%")
        st.caption("Shrake–Rupley SASA (Biopython), probe 1.4 Å, protein heavy atoms. Buried: relative SASA "
                   "below 0.20 of the maximum of Tien et al. 2013.")
        sdf = pd.DataFrame([{'Chain': r['chain_id'], 'Residue ID': r['residue_id'], 'Residue name': r['residue_name'],
                             'SASA (Å²)': r['sasa'], 'Relative SASA': r['relative_sasa'], 'Exposure': r['exposure']}
                            for r in surface['rows']])
        with st.expander("Per-residue SASA", expanded=False):
            render_table(sdf, formats={'SASA (Å²)': "{:.1f}", 'Relative SASA': "{:.2f}"}, max_height=380)
        st.download_button("Download SASA (CSV)", sdf.to_csv(index=False),
                           file_name=f"{st.session_state.structure_id}_sasa.csv", mime="text/csv")
    elif surface:
        st.warning(f"SASA could not be computed: {surface['error']}")
    co = contacts_res.get('contact_order', {})
    if co:
        render_table(pd.DataFrame([{'Chain': ch, 'Residues': v['length'], 'Atom contacts': v['contacts'],
                                    'Relative contact order': v['rco'], 'Absolute contact order': v['aco']}
                                   for ch, v in co.items()]),
                     formats={'Relative contact order': "{:.3f}", 'Absolute contact order': "{:.2f}"})
        st.caption("Contact order (Plaxco et al. 1998): heavy-atom pairs within 6 Å from different residues.")
    inter = contacts_res.get('interchain', [])
    if inter:
        st.markdown("**Inter-chain contacts** (any heavy atoms within 4.5 Å)")
        render_table(pd.DataFrame([{'Chain A': i['chain_a'], 'Chain B': i['chain_b'],
                                    'Residue pairs': i['residue_pairs'], 'Residues in A': i['residues_a'],
                                    'Residues in B': i['residues_b']} for i in inter]))
    cm = contacts_res.get('map')
    if cm and len(cm['residues']):
        with st.expander("Residue contact map", expanded=False):
            plots.show(plots.contact_map_plot(cm), use_container_width=True)
            design.how_to_read(
                f"Both axes list every residue in sequence order. A filled cell means two residues have heavy atoms within "
                f"{cm.get('cutoff', 4.5):g} Å of each other.",
                "The thick diagonal is neighbours along the chain; a helix widens it. Lines parallel to the diagonal are "
                "parallel β-strands, lines across it antiparallel strands.",
                "Blocks away from the diagonal are contacts between distant parts: domains packing together, or chains in contact.")


def display_distance_matrix(matrix_df, title):
    """Display distance matrix as a scrollable table without limits"""
    
    if matrix_df.empty:
        st.warning("No matrix data available")
        return
    
    st.subheader(title)
    
    # Round values for better display
    display_matrix = matrix_df.round(2)
    
    # Display the full matrix table (scrollable)
    st.dataframe(display_matrix, use_container_width=True)

def display_distance_analysis(distances):
    """Display alpha carbon distance analysis results with matrix visualizations"""
    st.subheader("Cα pairwise distances")
    
    if 'error' in distances:
        st.error(f"Distance analysis failed: {distances['error']}")
        return
    
    # Overall statistics
    if distances.get('overall_statistics'):
        stats = distances['overall_statistics']
        st.subheader("Overall distance statistics")
        
        col1, col2, col3, col4 = st.columns(4)
        with col1:
            st.metric("Total distances", f"{stats['count']:,}")
            st.metric("Mean distance (Å)", f"{stats['mean']:.2f}")
        with col2:
            st.metric("Median distance (Å)", f"{stats['median']:.2f}")
            st.metric("Std deviation (Å)", f"{stats['std']:.2f}")
        with col3:
            st.metric("Min distance (Å)", f"{stats['min']:.2f}")
            st.metric("Max distance (Å)", f"{stats['max']:.2f}")
        with col4:
            st.metric("Range (Å)", f"{stats['range']:.2f}")
            st.metric("Q25-Q75 (Å)", f"{stats['q25']:.2f} - {stats['q75']:.2f}")
    
    # Display chain-wise distance matrices
    if distances.get('chain_matrices'):
        st.subheader("Chain-wise distance matrices")
        
        for chain_id, matrix_df in distances['chain_matrices'].items():
            with st.expander(f"Chain {chain_id} matrix ({len(matrix_df)}x{len(matrix_df)} residues)"):
                
                # Display matrix as table
                display_distance_matrix(matrix_df, f"Chain {chain_id} Distance Matrix")
                
                # Download options
                col1, col2 = st.columns(2)
                with col1:
                    # CSV export
                    csv_data = matrix_df.to_csv()
                    st.download_button(
                        label=f"Download Chain {chain_id} Matrix (CSV)",
                        data=csv_data,
                        file_name=f"{st.session_state.structure_id}_chain_{chain_id}_matrix.csv",
                        mime="text/csv",
                        key=f"csv_matrix_{chain_id}"
                    )
                
                with col2:
                    # Excel export
                    excel_buffer = io.BytesIO()
                    with pd.ExcelWriter(excel_buffer, engine='openpyxl') as writer:
                        matrix_df.to_excel(writer, sheet_name=f'Chain_{chain_id}')
                    
                    excel_buffer.seek(0)
                    st.download_button(
                        label=f"Download Chain {chain_id} Matrix (Excel)",
                        data=excel_buffer.getvalue(),
                        file_name=f"{st.session_state.structure_id}_chain_{chain_id}_matrix.xlsx",
                        mime="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet",
                        key=f"excel_matrix_{chain_id}"
                    )
    
    # Chain-wise summary table
    if distances.get('distance_summary'):
        st.subheader("Distance summary by chain")
        summary_df = pd.DataFrame(distances['distance_summary']).rename(columns={
            'chain_id': 'Chain ID',
            'residue_count': 'Residues',
            'distance_count': 'Distance Pairs',
            'mean_distance': 'Mean (Å)',
            'median_distance': 'Median (Å)',
            'std_distance': 'SD (Å)',
            'min_distance': 'Minimum (Å)',
            'max_distance': 'Maximum (Å)',
            'range_distance': 'Range (Å)',
            'q25_distance': 'Q25 (Å)',
            'q75_distance': 'Q75 (Å)'
        })
        two_decimals = {col: "{:.2f}" for col in summary_df.columns if col.endswith('(Å)')}
        render_table(summary_df, formats={'Distance pairs': "{:,}", **two_decimals})

def display_sequence_analysis(sequences):
    """Display sequence analysis with chain-wise data and download options"""
    st.subheader("Sequence analysis")
    
    if 'error' in sequences:
        st.error(f"Sequence analysis failed: {sequences['error']}")
        return
    
    # Display extracted sequences
    if sequences.get('sequences'):
        render_table(pd.DataFrame([{
            'Chain': q['chain_id'], 'Sequence used': q.get('source', 'modelled residues').capitalize(),
            'Residues in sequence': q['length'], 'Residues modelled': q.get('modelled', q['length']),
            'Mass of sequence (Da)': q['molecular_weight'], 'Mass of modelled residues (Da)': q.get('modelled_molecular_weight', q['molecular_weight']),
            'Modified residues': ', '.join(q.get('modified_residues', [])) or '–'} for q in sequences['sequences']]),
            formats={'Mass of sequence (Da)': "{:,.1f}", 'Mass of modelled residues (Da)': "{:,.1f}"})
        st.subheader("Extracted protein sequences")
        
        for i, seq_data in enumerate(sequences['sequences']):
            chain_id = seq_data['chain_id']
            sequence = seq_data['sequence']
            
            with st.expander(f"Chain {chain_id}: {len(seq_data.get('analysed') or sequence)} residues in the sequence, "
                             f"{len(sequence)} modelled", expanded=False):
                if seq_data.get('deposited'):
                    st.text_area(f"Deposited sequence (chain {chain_id})", value=seq_data['deposited'], height=90,
                                 key=f"dep_{chain_id}_{i}")
                st.text_area(
                    f"Modelled residues (chain {chain_id})",
                    value=sequence,
                    height=90,
                    key=f"seq_{chain_id}_{i}"
                )
                
                # Download buttons for individual chain
                col1, col2 = st.columns(2)
                with col1:
                    st.download_button(
                        label=f"Download Chain {chain_id} (FASTA)",
                        data=f">Chain_{chain_id}_{st.session_state.structure_id}\n{sequence}",
                        file_name=f"{st.session_state.structure_id}_chain_{chain_id}.fasta",
                        mime="text/plain",
                        key=f"download_fasta_{chain_id}_{i}"
                    )
                with col2:
                    chain_info = next((c for c in st.session_state.pdb_data['chains'] if c['chain_id'] == chain_id), None)
                    if chain_info and 'loaded' in st.session_state:
                        content, ext = chain_pdb(st.session_state.loaded, st.session_state.pdb_data, chain_info)
                        st.download_button(
                            label=f"Download Chain {chain_id} ({ext.upper() if ext == 'pdb' else 'mmCIF'})",
                            data=content,
                            file_name=f"{st.session_state.structure_id}_chain_{chain_id}.{ext}",
                            mime="text/plain",
                            key=f"download_pdb_{chain_id}_{i}"
                        )
        
        # Download all sequences
        all_sequences = ""
        for seq_data in sequences['sequences']:
            all_sequences += f">Chain_{seq_data['chain_id']}_{st.session_state.structure_id}\n{seq_data['sequence']}\n"
        
        st.download_button(
            label="Download All Sequences (FASTA)",
            data=all_sequences,
            file_name=f"{st.session_state.structure_id}_all_sequences.fasta",
            mime="text/plain"
        )

def display_physicochemical_analysis(physichem):
    """Display physicochemical properties analysis"""
    st.subheader("Physicochemical properties")
    
    if 'error' in physichem:
        st.error(f"Physicochemical analysis failed: {physichem['error']}")
        return
    
    # Display amino acid composition
    if physichem.get('amino_acid_composition'):
        st.markdown("#### Amino acid composition")
        aa_df = pd.DataFrame(list(physichem['amino_acid_composition'].items()), 
                           columns=['Amino Acid', 'Count'])
        aa_df['Percentage (%)'] = aa_df['Count'] / aa_df['Count'].sum() * 100
        render_table(aa_df, formats={'Percentage (%)': "{:.2f}"}, max_height=420)
        
        # Composition chart
        plots.show(plots.composition_bar(aa_df['Amino Acid'].tolist(), aa_df['Percentage (%)'].tolist(), aa_df['Count'].tolist()),
                   use_container_width=True)
        design.how_to_read("Each bar is one amino acid's share of all residues in the analysed sequence; hover for the count.",
                           "Unusually high shares of a few residues (for example Gly and Pro, or Lys and Arg) can point to "
                           "collagen-like, disordered or nucleic-acid-binding segments.")
    
    # Display physicochemical properties
    if physichem.get('properties'):
        props = physichem['properties']
        st.markdown("#### Residue classes and molecular properties")
        
        # Row 1: the five mutually exclusive residue classes
        class_cols = st.columns(len(RESIDUE_CLASSES))
        for col, class_name in zip(class_cols, RESIDUE_CLASSES):
            with col:
                st.metric(
                    RESIDUE_CLASS_SHORT_LABELS[class_name],
                    f"{props[f'{class_name}_residues']:.1f}%",
                    help=f"{class_members(class_name)}; "
                         f"{props[f'{class_name}_count']} of {props['total_residues']} residues"
                )
        
        # Row 2: molecular properties
        col1, col2, col3, col4 = st.columns(4)
        with col1:
            st.metric("Molecular weight", f"{props['molecular_weight']/1000:.2f} kDa")
        with col2:
            st.metric("Isoelectric point", f"{props['isoelectric_point']:.2f}")
        with col3:
            st.metric("Protein chains", props['chain_count'])
        with col4:
            st.metric("Residues analysed", f"{props['total_residues']:,}")
        
        class_df = pd.DataFrame([
            {
                'Class': RESIDUE_CLASS_LABELS[name],
                'Residues included': class_members(name),
                'Count': props[f'{name}_count'],
                'Percentage (%)': props[f'{name}_residues']
            }
            for name in RESIDUE_CLASSES
        ])
        if props.get('nonstandard_count', 0):
            class_df.loc[len(class_df)] = ['Non-standard (no class)', 'X',
                                           props['nonstandard_count'],
                                           props['nonstandard_residues']]
        render_table(class_df, formats={'Percentage (%)': "{:.1f}"})
        st.caption("Molecular weight is the sum of the per-chain masses. The isoelectric point uses the "
                   "Bjellqvist pKa scale (as in ExPASy ProtParam) and includes the N- and C-terminus of every chain.")

def class_members(name):
    """Residues of a class, as shown to the user"""
    return ', '.join(sorted(RESIDUE_CLASSES[name]))

def display_hetatom_analysis():
    """Display HETATM analysis if present"""
    st.subheader("HETATM analysis")
    
    hetatm_data = st.session_state.hetatm_data
    
    # Filter HOH atoms based on user preference
    include_hoh = getattr(st.session_state, 'include_hoh', True)
    paired = list(zip(hetatm_data['records'], hetatm_data['raw_lines']))
    
    if include_hoh:
        st.info(f"{len(paired)} HETATM records detected (including HOH atoms)")
    else:
        hoh_count = sum(1 for record, _ in paired if record.get('residue_name') == 'HOH')
        paired = [(record, line) for record, line in paired if record.get('residue_name') != 'HOH']
        st.info(f"{len(paired)} HETATM records detected (excluding {hoh_count} HOH atoms)")
    
    filtered_records = [record for record, _ in paired]
    filtered_lines = [line for _, line in paired]
    
    if filtered_records:
        st.subheader("All HETATM records")
        hetatm_df = pd.DataFrame(filtered_records)
        
        # Show summary statistics
        col1, col2, col3 = st.columns(3)
        with col1:
            st.metric("Unique molecules", hetatm_df['residue_name'].nunique())
        with col2:
            st.metric("Chains with HETATM records", hetatm_df['chain_id'].nunique())
        with col3:
            st.metric("Total HETATM atoms", f"{len(hetatm_df):,}")
        
        # Keep the large HETATM table collapsed by default to avoid
        # rendering hundreds or thousands of rows in the frontend.
        with st.expander("View all HETATM records", expanded=False):
            preview_df = hetatm_df.head(100).rename(columns={
                'atom_serial': 'Serial', 'atom_name': 'Atom', 'residue_name': 'Residue',
                'chain_id': 'Chain', 'residue_number': 'Residue No.', 'x_coord': 'X',
                'y_coord': 'Y', 'z_coord': 'Z', 'occupancy': 'Occupancy',
                'temp_factor': 'B-factor', 'element': 'Element'
            })
            st.caption(
                f"Preview: first {len(preview_df)} of {len(hetatm_df)} records. "
                "Use the export buttons below to access all records."
            )
            render_table(preview_df, max_height=420)
        
        # Group by residue name for better organization
        residue_groups = (hetatm_df.groupby('residue_name').size()
                          .reset_index(name='Atom Count')
                          .rename(columns={'residue_name': 'Molecule (Residue Name)'})
                          .sort_values('Atom Count', ascending=False))
        
        st.subheader("HETATM summary by molecule type")
        render_table(residue_groups, formats={'Atom count': "{:,}"})
        
        # Export options
        st.subheader("Export HETATM data")
        col1, col2, col3 = st.columns(3)
        
        with col1:
            st.download_button(
                label="Download as CSV",
                data=hetatm_df.to_csv(index=False),
                file_name=f"{st.session_state.structure_id}_hetatm.csv",
                mime="text/csv"
            )
        
        with col2:
            st.download_button(
                label="Download as PDB",
                data=hetatm_pdb(filtered_lines, "EXTRACTED", st.session_state.structure_id),
                file_name=f"{st.session_state.structure_id}_hetatm.pdb",
                mime="text/plain"
            )
        
        with col3:
            if st.button("Show downloads by chain"):
                st.session_state.show_chain_hetatom_downloads = True
        
        # Chain-wise download options
        if getattr(st.session_state, 'show_chain_hetatom_downloads', False):
            st.subheader("Chain-wise HETATM downloads")
            create_chain_wise_hetatom_downloads(filtered_records, filtered_lines)

def create_chain_wise_hetatom_downloads(records, lines):
    """Create chain-wise HETATM download options"""
    
    chains = list(dict.fromkeys(record['chain_id'] for record in records))
    cols = st.columns(min(len(chains), 4))  # Max 4 columns
    
    for i, chain_id in enumerate(chains):
        with cols[i % 4]:
            chain_lines = [line for record, line in zip(records, lines) if record['chain_id'] == chain_id]
            label = chain_id or "(blank)"
            
            st.write(f"**Chain {label}**")
            st.write(f"{len(chain_lines)} HETATM atoms")
            
            st.download_button(
                label=f"Download Chain {label} PDB",
                data=hetatm_pdb(chain_lines, f"OF CHAIN {label}", st.session_state.structure_id),
                file_name=f"{st.session_state.structure_id}_chain_{chain_id or 'blank'}_hetatm.pdb",
                mime="text/plain",
                key=f"hetatom_chain_{chain_id or 'blank'}"
            )

if __name__ == "__main__":
    main()