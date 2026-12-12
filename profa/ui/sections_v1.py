"""Result sections for the version 1 analyses of Phases 2b and 2c, and the Compare and Batch views."""

from __future__ import annotations

import io

import numpy as np
import pandas as pd
import streamlit as st

from profa.analysis import compare as cmp
from profa.analysis import ensemble as ens
from profa.analysis import quality as qual
from profa.analysis import sequence_extras
from profa.ui import design
from profa.ui import plots
from profa.ui.tables import render_table

PLDDT_COLOURS = {'Very high': '#0053d6', 'Confident': '#65cbf3', 'Low': '#ffdb13', 'Very low': '#ff7d45'}


def _sid():
    return st.session_state.get('structure_id') or 'structure'


def _res(t):
    return f"{t['chain_id']}:{t['residue_name']}{t['residue_id']}"


def _download(df: pd.DataFrame, label: str, suffix: str, key: str | None = None):
    st.download_button(label, df.to_csv(index=False), file_name=f"{_sid()}_{suffix}.csv", mime="text/csv", key=key)


def _failed(block) -> bool:
    if isinstance(block, dict) and 'error' in block:
        st.warning(f"Not available: {block['error']}")
        return True
    return False


# ------------------------------------------------------------------ interactions
def display_interactions(inter):
    if _failed(inter):
        return
    s = inter['summary']
    c = st.columns(6)
    c[0].metric("Hydrogen bonds", f"{s['hydrogen_bonds']:,}")
    c[1].metric("Salt bridges", f"{s['salt_bridges']:,}")
    c[2].metric("Disulfides", f"{s['disulfides']:,}")
    c[3].metric("Aromatic pairs", f"{s['aromatic']:,}")
    c[4].metric("Cation–π", f"{s['cation_pi']:,}")
    c[5].metric("Hydrophobic cluster", f"{s['largest_hydrophobic_cluster']}", help="Residues in the largest hydrophobic cluster")
    st.caption("Heavy-atom geometry. Backbone hydrogen bonds use the DSSP energy; others use placed hydrogens "
               "(Baker and Hubbard criteria) or, for rotatable Ser/Thr/Tyr/Lys/Cys donors, heavy-atom angles. "
               "Salt bridges ≤ 4.0 Å, aromatic ring centroids ≤ 7.0 Å, cation–π ≤ 6.0 Å, hydrophobic carbons ≤ 4.5 Å.")
    tabs = st.tabs(["Hydrogen bonds", "Salt bridges", "Disulfides", "Aromatic and cation–π", "Hydrophobic clusters"])
    with tabs[0]:
        df = pd.DataFrame([{'Donor': _res(h['donor']), 'Donor atom': h['donor_atom'], 'Acceptor': _res(h['acceptor']),
                            'Acceptor atom': h['acceptor_atom'], 'D–A (Å)': h['distance'], 'Type': h['type'],
                            'Method': h['method']} for h in inter['hydrogen_bonds']])
        if len(df):
            kinds = st.multiselect("Show", sorted(df['Type'].unique()), default=sorted(df['Type'].unique()), key="hb_kinds")
            render_table(df[df['Type'].isin(kinds)], formats={'D–A (Å)': "{:.2f}"}, max_height=380)
            _download(df, "Download Hydrogen Bonds (CSV)", "hydrogen_bonds")
        else:
            st.info("No hydrogen bonds found.")
    with tabs[1]:
        df = pd.DataFrame([{'Anion': _res(x['anion']), 'Cation': _res(x['cation']), 'Distance (Å)': x['distance'],
                            'Between chains': 'Yes' if x['interchain'] else 'No'} for x in inter['salt_bridges']])
        if len(df):
            render_table(df, formats={'Distance (Å)': "{:.2f}"}, max_height=380)
            _download(df, "Download Salt Bridges (CSV)", "salt_bridges")
        else:
            st.info("No salt bridges found.")
    with tabs[2]:
        df = pd.DataFrame([{'Cys 1': _res(x['residue_1']), 'Cys 2': _res(x['residue_2']), 'SG–SG (Å)': x['distance']}
                           for x in inter['disulfides']])
        render_table(df, formats={'SG–SG (Å)': "{:.3f}"}) if len(df) else st.info("No disulfide bonds found.")
    with tabs[3]:
        df = pd.DataFrame([{'Ring 1': _res(x['residue_1']), 'Ring 2': _res(x['residue_2']), 'Centroid distance (Å)': x['distance'],
                            'Angle between rings (°)': x['angle'], 'Geometry': x['geometry']} for x in inter['aromatic']])
        st.markdown("**Aromatic pairs**")
        render_table(df, formats={'Centroid distance (Å)': "{:.2f}", 'Angle between rings (°)': "{:.0f}"}, max_height=300) \
            if len(df) else st.info("No aromatic pairs found.")
        df2 = pd.DataFrame([{'Cation': _res(x['cation']), 'Ring': _res(x['ring']), 'Distance (Å)': x['distance']}
                            for x in inter['cation_pi']])
        st.markdown("**Cation–π**")
        render_table(df2, formats={'Distance (Å)': "{:.2f}"}, max_height=300) if len(df2) else st.info("No cation–π pairs found.")
    with tabs[4]:
        cl = inter['hydrophobic']['clusters']
        if cl:
            render_table(pd.DataFrame([{'Cluster': k, 'Residues': c['size'],
                                        'Members': ', '.join(_res(r) for r in c['residues'][:40]) + (' …' if c['size'] > 40 else '')}
                                       for k, c in enumerate(cl[:20], start=1)]), max_height=380)
        else:
            st.info("No hydrophobic contacts found.")


# ------------------------------------------------------------------ interfaces
def display_interfaces(items):
    if not items or _failed(items):
        return
    st.subheader("Chain interfaces")
    df = pd.DataFrame([{'Chain A': x['chain_a'], 'Chain B': x['chain_b'], 'Buried surface (Å²)': x['buried_surface_area'],
                        'Interface Area per Side (Å²)': x['interface_area'], 'Interface Residues A': x['residues_a'],
                        'Interface Residues B': x['residues_b']} for x in items])
    render_table(df, formats={'Buried surface (Å²)': "{:,.0f}", 'Interface Area per Side (Å²)': "{:,.0f}"})
    st.caption("Buried surface = SASA(A) + SASA(B) − SASA(A+B), Shrake–Rupley, probe 1.4 Å. "
               "Interface residues lose more than 1 Å² on complex formation.")
    labels = [f"{x['chain_a']}–{x['chain_b']}" for x in items]
    pick = st.selectbox("Interface residues for", labels, key="iface_pick")
    x = items[labels.index(pick)]
    rdf = pd.DataFrame([{'Chain': r['chain_id'], 'Residue ID': r['residue_id'], 'Residue name': r['residue_name'],
                         'SASA Alone (Å²)': r['sasa_alone'], 'SASA in Complex (Å²)': r['sasa_complex'],
                         'Buried (Å²)': r['buried']} for r in x['residues']])
    render_table(rdf, formats={k: "{:.1f}" for k in ('SASA Alone (Å²)', 'SASA in Complex (Å²)', 'Buried (Å²)')}, max_height=360)
    _download(rdf, "Download Interface Residues (CSV)", f"interface_{pick}")


# ------------------------------------------------------------------ quality, C-beta, flexibility
def display_quality(q, cb, gnm, anm, loaded):
    if _failed(q):
        return
    rows = q['rows']
    if q['predicted']:
        c = st.columns(5)
        c[0].metric("Mean pLDDT", f"{q['mean_plddt']:.1f}")
        for k, (name, _) in enumerate(PLDDT_COLOURS.items(), start=1):
            c[k].metric(name, f"{100 * q['band_fractions'][name]:.1f}%")
        plots.show(plots.residue_profile(rows, 'plddt', 'pLDDT', 'band', PLDDT_COLOURS,
                                              hlines=[(90, '90'), (70, '70'), (50, '50')]), use_container_width=True)
        design.how_to_read(
            "<b>pLDDT</b> is AlphaFold's confidence in each residue's local structure, from 0 to 100, read from the B-factor "
            "column. Colours follow AlphaFold DB: very high above 90, confident 70–90, low 50–70, very low below 50.",
            "Above 90 the backbone and most side chains are usually reliable; 70–90 the backbone is good. Below 50 the region "
            "is often disordered in reality and its shape should not be interpreted.",
            "pLDDT says nothing about how domains sit relative to each other: use the PAE map for that.")
        _pae_block(loaded)
    else:
        c = st.columns(4)
        c[0].metric("Mean Cα B-factor", f"{q['mean_ca_b']:.1f} Å²")
        c[1].metric("High-B residues (z > 2)", f"{len(q['high_b_residues'])}")
        c[2].metric("Partial occupancy", f"{q['partial_occupancy']}")
        if not _failed(cb):
            c[3].metric("Cβ deviation outliers", f"{len(cb['outliers'])}")
        plots.show(plots.residue_profile(rows, 'normalised_b', 'Normalised Cα B (z)', hlines=[(2, 'z = 2')]),
                        use_container_width=True)
        design.how_to_read(
            "Each point is a residue's Cα B-factor as a <b>z-score within its chain</b>: (B − chain mean) / chain standard "
            "deviation, so chains refined differently can be compared.",
            "Above the dashed line (z = 2) a residue is much more mobile or less well ordered than the rest of its chain; "
            "loops and termini usually are. A whole region above it may be poorly defined in the density.",
            "For NMR models and most predicted models, B-factors are not experimental and this plot should not be read.")
    if not _failed(cb) and cb['rows']:
        with st.expander(f"Cβ deviation: {len(cb['outliers'])} outlier{'s' if len(cb['outliers']) != 1 else ''} ≥ 0.25 Å, "
                         f"mean {cb['mean']:.3f} Å", expanded=False):
            st.caption("Distance from the modelled Cβ to the ideal Cβ built from N, CA and C, as in MolProbity "
                       "(Lovell et al. 2003). Large values point to backbone or side-chain modelling problems.")
            df = pd.DataFrame([{'Chain': r['chain_id'], 'Residue ID': r['residue_id'], 'Residue name': r['residue_name'],
                                'Cβ Deviation (Å)': r['deviation']} for r in (cb['outliers'] or cb['rows'][:0])])
            if len(df):
                render_table(df, formats={'Cβ Deviation (Å)': "{:.3f}"}, max_height=320)
            _download(pd.DataFrame(cb['rows']), "Download Cβ Deviations (CSV)", "cbeta_deviation")
    if not _failed(gnm):
        st.markdown("**Elastic network flexibility (Gaussian network model)**")
        g = gnm['rows']
        x = [f"{r['chain_id']}:{r['residue_id']}" for r in g]
        corr = gnm['bfactor_correlation']
        msf = np.array([r['msf'] for r in g])
        plots.show(plots.two_series(x, (msf / msf.max()).tolist(), [r['bfactor'] for r in g],
                                         'GNM fluctuation (scaled)', 'pLDDT' if q['predicted'] else 'B-factor',
                                         'GNM mean-square fluctuation', 'pLDDT' if q['predicted'] else 'B (Å²)'),
                        use_container_width=True)
        hinges = ', '.join(f"{h['chain_id']}:{h['residue_name']}{h['residue_id']}" for h in gnm['hinges']) or 'none'
        design.how_to_read(
            f"<b>Blue</b>: how much each residue is predicted to fluctuate by a Gaussian network model, a network of springs "
            f"joining Cα atoms within {gnm['cutoff']} Å (Bahar et al. 1997), scaled so the largest is 1. "
            f"<b>Teal</b>: the {'pLDDT' if q['predicted'] else 'measured B-factor'}.",
            ("For a crystal structure the two usually agree, with r around 0.5–0.7. " if not q['predicted'] else
             "pLDDT runs the other way (high means confident, so usually rigid), so expect peaks of blue where teal dips. ")
            + (f"Here r = {corr:.2f}." if corr is not None else ""),
            "Peaks are loops and termini that the fold leaves free to move; minima are the well-packed core.",
            f"<b>Hinge residues</b>, where the slowest motion changes direction, are the likely pivots of domain motions: {hinges}.")
        with st.expander("Residue cross-correlation map (GNM)", expanded=False):
            cc = gnm['cross_correlation'] if gnm.get('cross_correlation') is not None else gnm['cross_correlation_binned']['matrix']
            binned = gnm.get('cross_correlation') is None
            plots.show(plots.heatmap(cc, 'Which residues move together', 'RdBu_r', -1, 1, colorbar_title='Correlation',
                                     axis_title='Residue index (sequence order, all chains)',
                                     subtitle=(f"{len(g):,} residues averaged into {len(cc)} × {len(cc)} cells" if binned
                                               else f"{len(g):,} residues")), use_container_width=True)
            design.how_to_read(
                "Each cell is the correlation between the fluctuations of two residues, from −1 to 1.",
                "<b>Red</b>: the two move in the same direction; <b>blue</b>: in opposite directions; white: independently.",
                "Red squares along the diagonal are domains or subunits moving as rigid blocks; blue between two blocks "
                "means they move against each other, as in a hinge or clamp.")
        if not _failed(anm):
            with st.expander("Anisotropic network model: slowest modes", expanded=False):
                xs = [f"{r['chain_id']}:{r['residue_id']}" for r in anm['rows']]
                plots.show(plots.line(list(range(1, len(xs) + 1)),
                                           {f"Mode {k + 1}": d for k, d in enumerate(anm['mode_displacements'][:3])},
                                           'Residue index (sequence order, all chains)', 'Relative displacement'),
                           use_container_width=True)
                design.how_to_read(
                    f"An anisotropic network model (springs between Cα atoms within {anm['cutoff']:g} Å; Atilgan et al. "
                    "2001) gives the protein's collective motions in 3D. These are the three slowest, the largest-scale ones.",
                    "Each line shows how far every residue moves in one motion, relative to the others. Peaks move most; "
                    "residues close to zero between two peaks act as hinges.",
                    "Slow modes often match real functional motions such as domain closure; they show the direction, not the "
                    "size, of the motion.")
        _download(pd.DataFrame([{k: r[k] for k in ('chain_id', 'residue_id', 'residue_name', 'msf', 'bfactor',
                                                   'slow_mode_1', 'slow_mode_2')} for r in g]),
                  "Download GNM Results (CSV)", "gnm")


def _pae_block(loaded):
    pae = st.session_state.get('pae_matrix')
    up = st.file_uploader("AlphaFold PAE file (JSON), optional", type=['json'], key="pae_upload")
    if up is not None:
        try:
            pae = qual.read_pae(up.getvalue()); st.session_state.pae_matrix = pae
        except Exception as exc:
            st.error(f"Could not read the PAE file: {exc}")
    if pae is not None:
        s = qual.pae_summary(pae)
        plots.show(plots.heatmap(pae, 'Where AlphaFold is sure of the arrangement', [[0, '#0b4f2a'], [0.5, '#7fc97f'], [1, '#ffffff']],
                                 0, 30, colorbar_title='PAE (Å)', axis_title='Residue index',
                                 hover='aligned on %{y}, residue %{x}: %{z:.1f} Å<extra></extra>'), use_container_width=True)
        design.how_to_read(
            "Each cell is AlphaFold's <b>predicted aligned error</b>: the expected error, in Å, in the position of residue x "
            "(across) when the model is superposed on residue y (up). Dark green is low error, white is high.",
            f"Mean {s['mean']:.1f} Å; {100 * s['fraction_below_cutoff']:.0f}% of residue pairs are below {s['cutoff']:g} Å.",
            "Dark squares on the diagonal are confidently predicted domains. If the block between two domains is also dark, "
            "their relative position is reliable; if it is pale, the domains are confident on their own but their "
            "arrangement is not.")


# ------------------------------------------------------------------ shape
def display_shape(sh):
    if _failed(sh) or 'whole' not in sh:
        return
    st.subheader("Shape and compactness")
    w = sh['whole']
    c = st.columns(5)
    c[0].metric("Rg (Cα)", f"{w['rg']:.2f} Å")
    c[1].metric("Rg / expected", f"{w['rg_ratio']:.2f}")
    c[2].metric("Shape anisotropy κ²", f"{w['anisotropy']:.3f}")
    c[3].metric("Asphericity", f"{w['asphericity']:.1f} Å²")
    c[4].metric("Dmax", f"{w['dmax']:.1f} Å")
    st.caption("From Cα atoms. Expected Rg of a compact globular protein of N residues: 2.2·N^0.38 Å (Skolnick et al. 1997). "
               "κ² is 0 for a sphere and 1 for a rod (Theodorou and Suter 1985).")
    if len(sh['chains']) > 1:
        render_table(pd.DataFrame([{'Chain': ch, 'Residues': v['residues'], 'Rg (Å)': v['rg'], 'Rg / Expected': v['rg_ratio'],
                                    'κ²': v['anisotropy'], 'Dmax (Å)': v['dmax']} for ch, v in sh['chains'].items()]),
                     formats={'Rg (Å)': "{:.2f}", 'Rg / Expected': "{:.2f}", 'κ²': "{:.3f}", 'Dmax (Å)': "{:.1f}"})


# ------------------------------------------------------------------ ligands and pockets
def display_ligands_pockets(ligs, pk):
    if isinstance(ligs, list) and ligs:
        df = pd.DataFrame([{'Ligand': f"{x['residue_name']} {x['chain_id']}{x['residue_id']}", 'Heavy atoms': x['heavy_atoms'],
                            'Site residues': len(x['residues']), 'Polar': x['contacts']['polar'],
                            'Hydrophobic': x['contacts']['hydrophobic'], 'Ionic': x['contacts']['ionic'],
                            'Metal': x['contacts']['metal'],
                            'Buried (%)': 100 * x['buried_fraction'] if x['buried_fraction'] is not None else float('nan')}
                           for x in ligs])
        render_table(df, formats={'Buried (%)': "{:.0f}"})
        st.caption("Site residues: any heavy atom within 4.0 Å of the ligand. Contact counts are atom pairs: polar N/O–N/O ≤ 3.5 Å, "
                   "hydrophobic C–C ≤ 4.0 Å, ionic ≤ 4.0 Å, metal ≤ 2.8 Å. Buried: share of the ligand's surface covered by protein.")
        labels = df['Ligand'].tolist()
        pick = st.selectbox("Binding site of", labels, key="lig_pick")
        x = ligs[labels.index(pick)]
        render_table(pd.DataFrame([{'Chain': r['chain_id'], 'Residue ID': r['residue_id'], 'Residue name': r['residue_name'],
                                    'Closest (Å)': r['min_distance'], 'Contacts': r['kinds']} for r in x['residues']]),
                     formats={'Closest (Å)': "{:.2f}"}, max_height=340)
    elif isinstance(ligs, list):
        st.caption("No ligands (hetero groups other than water) in contact with the protein.")
    if isinstance(pk, dict) and pk.get('pockets'):
        st.markdown("**Predicted pockets**")
        render_table(pd.DataFrame([{'Rank': p['rank'], 'Volume (Å³)': p['volume'], 'Buriedness (of 7)': p['mean_buriedness'],
                                    'Lining residues': len(p['residues']),
                                    'Residues': ', '.join(f"{r['chain_id']}:{r['residue_name']}{r['residue_id']}" for r in p['residues'][:18])
                                    + (' …' if len(p['residues']) > 18 else '')} for p in pk['pockets']]),
                     formats={'Volume (Å³)': "{:,.0f}", 'Buriedness (of 7)': "{:.1f}"}, max_height=380)
        st.caption(pk['method'] + ". Large internal cavities of oligomers can rank first.")
        flat = [{'pocket': p['rank'], 'volume': p['volume'], 'chain_id': r['chain_id'], 'residue_id': r['residue_id'],
                 'residue_name': r['residue_name']} for p in pk['pockets'] for r in p['residues']]
        _download(pd.DataFrame(flat), "Download Pocket Residues (CSV)", "pockets")
    elif isinstance(pk, dict) and pk.get('note'):
        st.caption(f"Pockets: {pk['note']}.")


# ------------------------------------------------------------------ ensembles
def display_ensemble(loaded):
    if loaded is None or loaded.model_count < 2:
        return
    key = ('ensemble', id(loaded))
    if st.session_state.get('ensemble_key') != key:
        with st.spinner("Comparing models..."):
            st.session_state.ensemble_result = ens.ensemble(loaded)
            st.session_state.ensemble_key = key
    e = st.session_state.ensemble_result
    if _failed(e):
        return
    c = st.columns(4)
    c[0].metric("Models", e['models'])
    c[1].metric("Common Cα atoms", e['residues'])
    c[2].metric("Mean pairwise RMSD", f"{e['mean_pairwise_rmsd']:.2f} Å")
    c[3].metric("Most central model", e['medoid_model'])
    rows = e['rows']
    x = [f"{r['chain_id']}:{r['residue_id']}" for r in rows]
    plots.show(plots.two_series(x, [r['rmsf'] for r in rows], [r['kappa_sd'] for r in rows],
                                'Cα RMSF', 'SD of κ across models', 'RMSF (Å)', 'κ standard deviation (°)',
                                colours=('cobalt', 'rose')), use_container_width=True)
    design.how_to_read(
        "<b>Blue</b>: how far each residue's Cα wanders between models (root-mean-square fluctuation, after superposing every "
        "model on the mean structure). <b>Rose</b>: how much its κ angle varies between models.",
        "Where both are high, the region is genuinely variable, often a loop or terminus. High RMSF with low κ spread means "
        "a stretch that moves as a rigid piece; high κ spread with low RMSF means local backbone rearrangement in place.",
        "κ needs no superposition, so its spread is not affected by how the models were aligned.")
    with st.expander("Pairwise RMSD between models", expanded=False):
        lab = [str(k) for k in range(1, e['models'] + 1)]
        plots.show(plots.heatmap(e['pairwise_rmsd'], 'How alike the models are', 'Viridis', labels=lab,
                                 colorbar_title='Cα RMSD (Å)', axis_title='Model',
                                 hover='models %{x} and %{y}: %{z:.2f} Å<extra></extra>'), use_container_width=True)
        design.how_to_read("Each cell is the Cα RMSD between two models after superposition; darker is more alike.",
                           "Dark blocks are families of similar models; a model that is pale against all others is an outlier "
                           "conformation. The most central model is the one most like all the rest.")
    _download(pd.DataFrame(rows), "Download Ensemble Table (CSV)", "ensemble")


# ------------------------------------------------------------------ sequence extras
def display_sequence_extras(sequences):
    seqs = (sequences or {}).get('sequences', [])
    ex = sequence_extras.analyse(seqs)
    if not ex['chains']:
        return
    st.markdown("#### More sequence properties (per chain)")
    render_table(pd.DataFrame([{'Chain': ch, 'Length': v['length'], 'GRAVY': v['gravy'], 'Instability index': v['instability_index'],
                                'Stable (≤ 40)': 'Yes' if v['stable'] else 'No', 'Aliphatic index': v['aliphatic_index'],
                                'Aromaticity': v['aromaticity'], 'ε280 Reduced (M⁻¹cm⁻¹)': v['extinction_reduced'],
                                'ε280 Cystines (M⁻¹cm⁻¹)': v['extinction_cystines'], 'Abs 0.1% (Cystines)': v['abs01_cystines']}
                               for ch, v in ex['chains'].items() if v]),
                 formats={'GRAVY': "{:.3f}", 'Instability index': "{:.2f}", 'Aliphatic index': "{:.2f}", 'Aromaticity': "{:.3f}",
                          'ε280 Reduced (M⁻¹cm⁻¹)': "{:,.0f}", 'ε280 Cystines (M⁻¹cm⁻¹)': "{:,.0f}", 'Abs 0.1% (Cystines)': "{:.3f}"})
    st.caption("As in ExPASy ProtParam: GRAVY (Kyte and Doolittle 1982), instability index (Guruprasad et al. 1990), "
               "aliphatic index (Ikai 1980), aromaticity (Lobry and Gautier 1994), extinction coefficient at 280 nm "
               "(Pace et al. 1995). Computed with Biopython; non-standard residues left out.")
    c1, c2 = st.columns(2)
    with c1:
        chains = [ch for ch, v in ex['hydropathy'].items() if v]
        if chains:
            ch = st.selectbox("Hydropathy profile of chain", chains, key="kd_chain") if len(chains) > 1 else chains[0]
            prof = ex['hydropathy'][ch]
            plots.show(plots.line(list(range(5, 5 + len(prof))), {'Kyte–Doolittle (window 9)': prof},
                                  'Residue position (window centre)', 'Hydropathy (Kyte–Doolittle)', zero=True),
                       use_container_width=True)
            design.how_to_read("Average Kyte–Doolittle hydropathy over 9 residues. Above zero is hydrophobic, below is "
                               "hydrophilic.",
                               "Hydrophobic peaks usually lie buried in the core; hydrophilic dips are usually on the surface. "
                               "Kyte and Doolittle used a 19-residue window and a mean above 1.6 to suggest a membrane-spanning "
                               "helix, so this shorter window shows finer features.")
    with c2:
        cc = ex['charge_curve']
        plots.show(plots.line(cc['ph'], {'Net charge': cc['charge']}, 'pH', 'Net charge (elementary charges)', zero=True),
                   use_container_width=True)
        design.how_to_read("Net charge of all chains together at each pH, from Bjellqvist pKa values (as for the pI).",
                           "The curve crosses zero at the isoelectric point, where solubility is usually lowest. Its value at "
                           "the pH of your buffer is the charge to expect, for example in ion-exchange chromatography.")


# ------------------------------------------------------------------ compare view
EXAMPLE_PAIRS = [
    ("Adenylate kinase", "4AKE", "1AKE", "The lid closes over an inhibitor."),
    ("Calmodulin", "1CFD", "1CLL", "Calcium reshapes both lobes."),
    ("HIV protease", "3PHV", "1HSG", "HIV-1 free, HIV-2 with a drug."),
    ("Haemoglobin", "4HHB", "1HHO", "Deoxy and oxy states."),
]


def _use_pair(a: str, b: str, name: str) -> None:
    st.session_state.cmp_id_0, st.session_state.cmp_id_1 = a, b
    st.session_state.cmp_run = True
    st.session_state.cmp_pair_name = name


def compare_view(load_any):
    """Two structures: TM-score superposition and per-residue changes in the C-alpha virtual angles."""
    from profa.ui import infographics
    cols = st.columns(2, gap="medium")
    loaded = []
    for k, col in enumerate(cols):
        with col:
            with st.container(border=True):
                st.markdown(f"##### Structure {'AB'[k]}")
                ident = st.text_input("PDB ID or UniProt accession", key=f"cmp_id_{k}",
                                      placeholder="for example 4AKE" if k == 0 else "for example 1AKE")
                up = st.file_uploader("Or upload a file", key=f"cmp_up_{k}", type=['pdb', 'ent', 'cif', 'mmcif', 'gz'])
            loaded.append((ident, up))
    go = st.button("Compare structures", type="primary", key="cmp_go", icon=":material/compare_arrows:")
    with st.container(border=True):
        st.markdown("##### Or try a known pair")
        ex = st.columns(len(EXAMPLE_PAIRS), gap="small")
        for col, (name, a, b, note) in zip(ex, EXAMPLE_PAIRS):
            with col:
                st.button(f"{name}", key=f"cmp_ex_{a}", on_click=_use_pair, args=(a, b, name), use_container_width=True)
                st.markdown(f'<div class="pf-pair">{a} and {b}<br>{note}</div>', unsafe_allow_html=True)
    if go or st.session_state.pop('cmp_run', False):
        if go:
            st.session_state.pop('cmp_pair_name', None)
        objs = []
        for k, (ident, up) in enumerate(loaded):
            try:
                obj = load_any(ident, up)
            except Exception as exc:
                st.error(f"Structure {'AB'[k]}: {exc}")
                return
            if obj is None:
                st.error(f"Structure {'AB'[k]}: enter an ID or upload a file.")
                return
            objs.append(obj)
        st.session_state.cmp_objs = objs
    objs = st.session_state.get('cmp_objs')
    if not objs:
        infographics.compare_explainer()
        return
    from profa.core.structure_data import build_pdb_data
    da, db = build_pdb_data(objs[0], 0), build_pdb_data(objs[1], 0)
    chains_a = [c['chain_id'] for c in da['chains'] if c['chain_type'] == 'Protein']
    chains_b = [c['chain_id'] for c in db['chains'] if c['chain_type'] == 'Protein']
    st.subheader(f"{da.get('structure_id')} and {db.get('structure_id')}"
                 + (f": {st.session_state.cmp_pair_name.lower()}" if st.session_state.get('cmp_pair_name') else ''))
    c1, c2, _ = st.columns([1, 1, 2])
    ca = c1.selectbox(f"Chain of {da.get('structure_id')}", chains_a, key="cmp_ca")
    cb = c2.selectbox(f"Chain of {db.get('structure_id')}", chains_b, key="cmp_cb")
    r = cmp.compare(da, db, ca, cb)
    if 'error' in r:
        st.error(r['error'])
        return
    from profa.ui import design
    design.readout([(f"TM-score, by {da.get('structure_id')}:{ca}", f"{r['tm_score_a']:.3f}", None),
                    (f"TM-score, by {db.get('structure_id')}:{cb}", f"{r['tm_score_b']:.3f}", None),
                    ("Cα RMSD", f"{r['rmsd']:.2f} Å", f"{r['aligned']} paired residues"),
                    ("Sequence identity", f"{100 * r['identity']:.0f}%", None),
                    ("Mean |Δκ|", f"{r['mean_abs_delta_kappa']:.2f}°" if r['mean_abs_delta_kappa'] is not None else '–', None)],
                   kappa_labels=("Mean |Δκ|",))
    st.caption("TM-score above 0.5 means the same fold; 1 is identical. RMSD over all paired Cα atoms.")
    rows = r['rows']
    x = [f"{q['chain_a']}:{q['residue_a']}" for q in rows]
    plots.show(plots.two_series(x, [q['shift'] for q in rows], [q['delta_kappa'] for q in rows],
                                'Cα shift after superposition', 'Δκ (B − A)', 'Shift (Å)', 'Δκ, change in κ (°)',
                                colours=('cobalt', 'rose')), use_container_width=True)
    design.how_to_read(
        "<b>Blue</b>: how far each paired Cα of B sits from its partner in A after superposition. <b>Rose</b>: how much the "
        "backbone bend at that residue changed (κ in B minus κ in A).",
        "A domain that moves as a rigid body shows a long stretch of large shift but small Δκ; the residues that make it "
        "move show up as sharp Δκ spikes at the edges of that stretch. These are the hinges.",
        "Between identical chains in one crystal (six pairs from 4HHB, 1HSG, 4AKE and 1J7W) the median |Δκ| is 1.5–3° and 95% of residues differ by less than 5–11°, so larger Δκ values mark real changes.")
    st.markdown("**Largest changes in the Cα virtual bond angle**")
    render_table(pd.DataFrame([{'Residue A': f"{q['chain_a']}:{q['name_a']}{q['residue_a']}",
                                'Residue B': f"{q['chain_b']}:{q['name_b']}{q['residue_b']}", 'κ A (°)': q['kappa_a'],
                                'κ B (°)': q['kappa_b'], 'Δκ (°)': q['delta_kappa'],
                                'Δτ (°)': q['delta_tau'] if q['delta_tau'] is not None else float('nan'),
                                'Cα Shift (Å)': q['shift']} for q in r['largest_angle_changes']]),
                 formats={'κ A (°)': "{:.2f}", 'κ B (°)': "{:.2f}", 'Δκ (°)': "{:+.2f}", 'Δτ (°)': "{:+.1f}", 'Cα Shift (Å)': "{:.2f}"})
    st.download_button("Download comparison (CSV)", pd.DataFrame(rows).to_csv(index=False),
                       file_name=f"{da.get('structure_id')}_{ca}_vs_{db.get('structure_id')}_{cb}.csv", mime="text/csv")


# ------------------------------------------------------------------ batch view
def batch_view(load_any):
    from profa.analysis.batch import summarise
    from profa.ui import infographics
    with st.container(border=True):
        c1, c2 = st.columns(2, gap="medium")
        ids = c1.text_area("PDB IDs or UniProt accessions, one per line or separated by commas", key="batch_ids", height=132,
                           placeholder="1CRN\n1HSG\nP69905")
        ups = c2.file_uploader("And/or upload files", type=['pdb', 'ent', 'cif', 'mmcif', 'gz'], accept_multiple_files=True,
                               key="batch_up")
        b1, b2, _ = st.columns([1, 1.25, 2.2], gap="small")
        go = b1.button("Run the batch", type="primary", key="batch_go", icon=":material/play_arrow:", use_container_width=True)
        b2.button("Fill in an example set", key="batch_ex", icon=":material/playlist_add:", use_container_width=True,
                  on_click=lambda: st.session_state.update(batch_ids="1CRN\n1UBQ\n1HSG\n4AKE\n4HHB\nP69905"))
    if go:
        items = [x.strip() for x in ids.replace(',', '\n').split('\n') if x.strip()]
        jobs = [(x, None) for x in items] + [(None, u) for u in (ups or [])]
        rows, errors = [], []
        bar = st.progress(0.0)
        for k, (ident, up) in enumerate(jobs):
            name = ident or up.name
            try:
                obj = load_any(ident, up)
                rows.append(summarise(obj, name))
            except Exception as exc:
                errors.append(f"{name}: {exc}")
            bar.progress((k + 1) / max(1, len(jobs)), text=f"{k + 1} of {len(jobs)} structures")
        bar.empty()
        st.session_state.batch_rows = rows
        st.session_state.batch_errors = errors
    rows = st.session_state.get('batch_rows')
    if rows:
        df = pd.DataFrame(rows)
        fmt = {c: "{:,.2f}" for c in df.columns if df[c].dtype.kind == 'f'}
        render_table(df, formats=fmt, max_height=520)
        c1, c2, _ = st.columns([1, 1, 2])
        c1.download_button("Download the table (CSV)", df.to_csv(index=False), file_name="profa_batch_summary.csv", mime="text/csv",
                           icon=":material/download:", use_container_width=True)
        buf = io.BytesIO(); df.to_excel(buf, index=False)
        c2.download_button("Download the table (Excel)", buf.getvalue(), file_name="profa_batch_summary.xlsx",
                           icon=":material/table_view:", use_container_width=True)
    for e in st.session_state.get('batch_errors') or []:
        st.warning(e)
    if not rows:
        infographics.batch_explainer()


# ------------------------------------------------------------------ overview
def display_overview(results, loaded):
    from profa.report.builder import highlights
    from profa.report.tables import summary
    from profa.ui import design
    s = summary(results, loaded)
    q = s['predicted']
    design.readout([
        ("Smallest Cα angle", f"{s['smallest_angle']:.2f}°" if s['smallest_angle'] else '–', s['smallest_at']),
        ("Unusual Cα angles", s['unusual_angles'], f"of {s['angles']:,}" if s['angles'] else None),
        ("Ramachandran", f"{s['rama_favoured']:.1f}%" if s['rama_favoured'] is not None else '–',
         f"favoured, {s['rama_outliers']} outlier{'s' if s['rama_outliers'] != 1 else ''}" if s['rama_n'] else None),
        ("Helix / strand", f"{s['helix']:.0f}% / {s['strand']:.0f}%", None),
        ("Mean pLDDT" if q else "Resolution",
         f"{s['mean_plddt']:.1f}" if q and s['mean_plddt'] else (f"{s['resolution']} Å" if s['resolution'] not in (None, 'N/A') else '–'),
         'AlphaFold confidence' if q else (s['method'] or '').capitalize() or None),
        ("Residues", f"{s['residues']:,}" if s['residues'] else '–', f"{s['chains']} chain{'s' if s['chains'] != 1 else ''}"),
        ("Molecular weight", f"{s['molecular_weight'] / 1000:,.2f} kDa" if s['molecular_weight'] else '–',
         f"pI {s['pi']:.2f}" if s['pi'] else None),
        ("Radius of gyration", f"{s['rg']:.1f} Å" if s['rg'] else '–',
         f"{s['rg_ratio']:.2f} × expected" if s['rg_ratio'] else None),
        ("Hydrogen bonds", s['hydrogen_bonds'] if s['hydrogen_bonds'] is not None else '–',
         f"{s['salt_bridges']} salt bridges" if s['salt_bridges'] is not None else None),
        ("Ligands / pockets", f"{s['ligands']} / {s['pockets']}", None),
    ], kappa_labels=("Smallest Cα angle", "Unusual Cα angles"))
    st.subheader("What stands out")
    design.findings(highlights(results))
