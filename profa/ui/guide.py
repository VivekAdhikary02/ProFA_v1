"""Guide page: how to use ProFA."""

import streamlit as st

TOC = """
- [What ProFA does](#what-profa-does)
- [Load and run](#load-and-run)
- [Results pages](#results-pages)
- [3D viewer](#3d-viewer)
- [Compare and batch](#compare-and-batch)
- [PDF report and export](#pdf-report-and-export)
- [Notes and Limitations](#notes-and-limitations)
- [Light and dark](#light-and-dark)
- [Worked example](#worked-example)
- [Troubleshooting](#troubleshooting)
- [Contact](#contact)
"""


def render():
    from profa.ui import infographics
    infographics.guide_map()
    st.markdown("<div style='height:0.6rem'></div>", unsafe_allow_html=True)
    left, right = st.columns([3, 1], gap="large")
    with right:
        items = [l[2:] for l in TOC.strip().split('\n')]
        links = ''.join(f'<a href="{l[l.index("(") + 1:-1]}" target="_self">{l[1:l.index("]")]}</a>' for l in items)
        st.markdown(f'<div class="pf-toc"><div class="h">On this page</div>{links}</div>', unsafe_allow_html=True)
    with left:
        st.markdown(r"""
        ## What ProFA does

        ProFA analyses one protein structure, compares two, or summarises many. Its centre is the **Cα virtual bond angle
        κ**: the angle at each residue's Cα between the Cα atoms of its two neighbours, CA(i−1)–CA(i)–CA(i+1). ProFA measures
        every κ, ranks each one against 215,403 residues from 1,177 high-quality chains of the MolProbity Top8000 set, of the
        same residue type and secondary structure, and flags the unusual ones. Around it sit the analyses a structure paper
        usually needs: secondary structure, Ramachandran and Cβ validation, interactions, surfaces and interfaces, ligands and
        pockets, quality and flexibility, shape, sequence properties, ensembles, comparisons and reports.

        **In simple words.** A structure file is a list of atoms with x, y, z positions; ProFA turns that list into answers:
        how the chain is folded, what holds it together, where the weak or strange spots are, and how it compares with other
        structures. Think of the backbone as a string of beads, one bead per residue: its Cα atom. Take any three beads in a
        row; the angle at the middle bead is κ. Helices coil tightly, so κ is small, about 91°. β-strands are stretched out,
        so κ is wide, about 120–125°. A very small or very large κ means the backbone is squeezed or stretched in an unusual
        way, which can be a modelling error or a residue under real strain at an important site. The ranking is what makes κ
        easy to read: instead of "κ = 85°", ProFA tells you, for example, that this κ is smaller than 99.6% of glutamate
        residues in helices.

        In summary, ProFA takes any protein structure, ranks every backbone angle against 215,403 high-quality residues
        to find the unusual spots, and surrounds that with the standard structural analyses, a 3D viewer, comparisons and a
        PDF report.

        ## Load and run

        On the **Start** page, fetch a four-character PDB ID (from the RCSB PDB) or a UniProt accession (the AlphaFold DB
        model and its predicted aligned error), upload a PDB or mmCIF file (plain or .gz), or open an example. The setup page
        then shows what was read and four options:

        - **Model**: for files with several models, such as NMR ensembles.
        - **Flag range**: κ below this percentile, or above its mirror, is flagged (default 0.5 and 99.5).
        - **Atoms for radius of gyration and hull area** on the Geometry page: all atoms, all but water, protein, protein heavy atoms or Cα.
        - **Skip angles across chain breaks** (on): a break is a peptide C–N distance above 2.5 Å (or a Cα–Cα step above 4.5 Å
          when the backbone carbonyl is missing); no κ is measured across it.

        In simple words: the default flag range marks the rarest 1 in 200 angles at each end, and skipping chain breaks stops
        ProFA measuring a false angle across a gap where residues are missing from the model. The Start page also shows all
        twenty amino acids turning in 3D, with the Cα ringed in rose: click one to read its card. Its κ explainer lets you drag
        the middle Cα atom and see where that κ falls in real proteins.

        **Run the analysis** computes everything at once. Most structures take seconds; very large assemblies take longer
        (β-galactosidase, 4,088 residues, about 80 s; GroEL–GroES, 8,015 residues, about 3 minutes).

        ## Results pages

        After a run, the sidebar lists one page per topic under **Results for** the structure. Each page opens with the
        structure's **angle fingerprint**: every κ in sequence order, unusual ones as rose dots. Every chart has a short
        *How to read this* note beneath it. Clicking a point in the angle profile or the κ–τ map, or a residue in the 3D viewer,
        makes that residue the focus everywhere.

        Here is what each page shows, in simple words, with the formula behind each number.

        ### Overview

        The headline numbers in boxes: smallest κ, number of unusual angles, Ramachandran score, helix and strand content,
        resolution (or mean pLDDT for AlphaFold models), residues and chains, molecular weight and pI, radius of gyration,
        hydrogen bonds and salt bridges, ligands and pockets. Below them, **What stands out** lists the findings worth a second
        look.

        ### Cα angles

        The core page. For every residue:

        - **κ (kappa)** = the angle at CA(i) between CA(i−1) and CA(i+1): how sharply the string bends.
        - **τ (tau)** = the twist (dihedral angle) across four consecutive Cα atoms, CA(i−1) to CA(i+2): which way the string
          turns. Helices twist one way, strands another.
        - **Percentile**: where κ ranks among reference residues of the same amino acid and secondary structure.
        - **Flags**: *compressed* when κ is below the low cut-off, *extended* when it is above the high one, and *rare
          angle–torsion pair* when the combination of κ and τ falls where fewer than 0.5% of reference residues sit. Glycine,
          being so flexible, has its own map.
        - **Modified residues** use their parent's statistics; selenomethionine, for example, is treated as methionine.

        You see the angle profile along the chain, the κ–τ map (like a Ramachandran plot, but for the Cα string) and a table.

        ### Backbone

        **Secondary structure** comes from DSSP, the standard method for deciding which residues are in helices, strands or
        turns. It finds backbone hydrogen bonds with a simple electrical energy between the C=O of one residue and the N–H of
        another, where each r is the distance between two of those atoms:

        E = 0.084 × 332 × (1/r_ON + 1/r_CH − 1/r_OH − 1/r_CN) kcal/mol

        Below −0.5 kcal/mol it counts as a hydrogen bond. Patterns of these bonds define the shapes: H (α-helix), G (3₁₀
        helix), I (π-helix), E (strand), B (bridge), T (turn) and S (bend). For a simpler view they become three states:
        helix (H, G, I), strand (E, B) and coil (everything else).

        **Ramachandran plot.** Each residue has two backbone twists, φ (phi) and ψ (psi), and only some combinations are
        comfortable. Each residue is checked against the MolProbity reference maps for six classes: general, glycine, Ile/Val,
        the residue before a proline, trans-proline and cis-proline. *Favoured* means inside the region that holds 98% of
        good structures; *outlier* means a region almost no good structure visits (below 0.05% for general residues, 0.1–0.2%
        for the special classes). A good structure has more than 98% favoured and almost no outliers.

        **Cβ deviation.** ProFA builds where the Cβ atom should be from the backbone (N, Cα, C) and measures how far the real
        Cβ is from that spot. More than 0.25 Å suggests a distorted residue, the same test MolProbity uses.

        ### Interactions

        What holds the protein together, judged by distances between heavy atoms (not hydrogens):

        - **Backbone hydrogen bonds**: from DSSP, as above.
        - **Other hydrogen bonds**: donor to acceptor at most 3.5 Å. Where the hydrogen's position is fixed by geometry, it is
          placed and the angle is checked too (H to acceptor ≤ 2.5 Å, angle ≥ 120°). Ser, Thr, Tyr, Lys and Cys hydrogens can
          rotate, so for these an angle window of 90–150° on the heavy atoms is used instead.
        - **Salt bridges**: a negative group (Asp or Glu oxygen) within 4.0 Å of a positive one (Lys, Arg or His nitrogen).
        - **Disulfide bonds**: two cysteine sulfurs within 2.5 Å.
        - **Aromatic stacking**: ring centres within 7.0 Å; *parallel* if the rings are within 30° of each other, *T-shaped*
          if beyond 60°.
        - **Cation–π**: a Lys or Arg positive charge within 6.0 Å of an aromatic ring centre.
        - **Hydrophobic contacts**: non-polar carbons within 4.5 Å.

        The **contact map** is a square picture of which residues touch which (heavy atoms within 4.5 Å); bands parallel to
        the diagonal show helices and strands. **Relative contact order** summarises how long-range the fold is:

        RCO = (1 / (L × N)) × Σ |i − j|

        The sum runs over the N residue pairs in contact (heavy atoms within 6 Å), L is the chain length, and |i − j| is how
        far apart the two residues are in the sequence. A high RCO means residues far apart in sequence touch in 3D, typical
        of β-rich folds, which fold slowly.

        ### Surfaces and interfaces

        **Solvent accessible surface area (SASA).** Imagine rolling a water-sized ball (radius 1.4 Å) over the protein: SASA
        is the area its centre can touch. ProFA uses the Shrake–Rupley method, placing 200 points on a sphere around each atom
        and counting those not buried inside neighbouring atoms. Atom sizes are the ProtOr radii (1.42–1.88 Å), the defaults
        of FreeSASA.

        - **Relative SASA** = a residue's SASA ÷ the most it could have when fully exposed; below 0.20 counts as buried.
        - **Buried surface area** between two chains A and B: BSA = SASA(A alone) + SASA(B alone) − SASA(A and B together),
          the surface that disappears when the chains touch. Residues that lose more than 1 Å² are interface residues.

        ### Quality and flexibility

        The **B-factor** (temperature factor) says how blurry each atom is in the crystal. It is normalised within each chain,
        normalised B = (B − chain average) ÷ chain standard deviation, which removes differences between crystals; above 2
        means much floppier than the rest of the chain. For AlphaFold models, pLDDT (AlphaFold's confidence, 0–100) is shown
        in its standard bands instead.

        **Gaussian network model (GNM).** Think of each Cα as a ball, with springs joining every pair closer than 7.3 Å. ProFA
        writes this network as a matrix (the Kirchhoff matrix Γ) and inverts it. The fluctuation of residue i is the i-th
        diagonal value of the inverted matrix: residues with few springs (loops, ends) wobble more. The cross-correlation shows
        which residues move together (positive) or in opposite directions (negative), and **hinges** are where the slowest,
        largest motion changes direction: the joints of the protein.

        **Anisotropic network model (ANM)** is the same idea in 3D (springs within 15 Å) and gives the directions of the ten
        slowest motions, which can be animated. There is no size limit: large proteins use faster solvers that give the same
        values.

        ### Ligands and pockets

        - **Ligand site**: every residue with an atom within 4.0 Å of the ligand.
        - **Burial** = 1 − (ligand SASA in the complex ÷ ligand SASA alone); 89% buried means the ligand is mostly tucked
          inside.
        - **Pockets**: ProFA lays a 1 Å grid over the protein. An empty grid point is a pocket point when protein lies on both
          sides of it in at least 5 of 7 directions, meaning it is enclosed. Neighbouring pocket points join into pockets,
          ranked by volume (the LIGSITE approach).

        ### Geometry and distances

        **Radius of gyration** says how spread out the protein is, the average distance of its atoms from the centre:

        Rg = √((1/N) × Σ |rᵢ − r̄|²)

        The **expected Rg** of a compact globular protein of N residues is 2.2 × N^0.38 Å. A ratio near 1.0 means compact;
        much larger means elongated or partly unfolded. **Shape descriptors** come from the gyration tensor, a 3 × 3 matrix
        of the spread in each direction: *asphericity* (how far from a sphere, 0 for a perfect sphere, in Å²),
        *acylindricity* (how far from a cylinder, in Å²) and *relative shape anisotropy* (0 for a sphere, 1 for a rod). The
        **convex-hull area** is the area of a shrink-wrap around the protein. You can also measure the distance between any
        residues or atoms you pick.

        ### Sequence

        ProFA uses the **deposited sequence** (SEQRES or entity_poly) when the file has it, so disordered residues missing
        from the model still count.

        - **Molecular weight** = the sum of the amino acid masses − (n − 1) × 18.015 Da per chain, the water lost in each
          peptide bond.
        - **pI** (isoelectric point): the pH at which the protein's net charge is zero, found by searching pH values with the
          same pKa values as ExPASy.
        - **GRAVY**: the average hydrophobicity on the Kyte–Doolittle scale; positive means hydrophobic overall.
        - **Instability index**: above 40 suggests the protein may be unstable in a test tube.
        - **Aliphatic index** = Ala% + 2.9 × Val% + 3.9 × (Ile% + Leu%); higher means more heat-stable.
        - **ε280** (extinction coefficient), how strongly the protein absorbs light at 280 nm, used to measure its
          concentration: ε280 = 5,500 × Trp + 1,490 × Tyr + 125 × disulfides.
        - **Composition chart**: each amino acid's percentage, coloured by the five Lehninger classes.

        ### Ensemble

        For files with several models, such as NMR bundles, the models are superposed on the Cα atoms present in all of them.
        Per residue you get the **RMSF**, how far each Cα moves around the mean structure, and the **spread of κ** across
        models, a measure of local flexibility that needs no superposition. The page also gives the RMSD between every pair
        of models and the **medoid**, the model closest on average to all the others.

        ## 3D viewer

        Mol* in the browser: seven representations, fifteen colourings (chain, secondary structure, κ, κ percentile, unusual
        angles, Ramachandran, B-factor or pLDDT, hydropathy, flexibility, exposure, interfaces, pockets, ligand sites and more),
        and the smallest or unusual Cα angles drawn as arcs with labels such as *Trp 6  κ 85.6°*. Each label is pinned to its
        Cα by a dot and a short line and stays on top of the model in every pose, even when the residue turns to the back. Click a residue to read all
        its values. **Save image**, **Reset view**, **Spin**, and **Download the scene** (MolViewSpec, opens at molstar.org/viewer).
        Mol* is the same viewer the RCSB PDB uses on its website.

        ## Compare and batch

        **Compare structures** pairs the residues of one chain from each structure by sequence alignment, superposes them for
        the best TM-score and reports TM-score (normalised by each chain), Cα RMSD, sequence identity, and per residue the Cα
        shift, Δκ and Δτ. Between identical chains of one crystal the median |Δκ| is 1.5–3° and 95% of residues differ by
        less than 5–11°, so that is the noise level to expect in Compare. Four tested example pairs are one click away. **Batch summary** gives one row of key values for each
        of any number of structures, as CSV or Excel.

        In simple words: the TM-score runs from 0 to 1; above 0.5 the two chains share the same fold, and unrelated proteins
        score about 0.17. Cα RMSD is the average distance between paired Cα atoms after superposition, in Å. Δκ needs no
        superposition at all, because angles do not depend on how the structures are oriented, so it shows cleanly where the
        backbone itself changed shape: against the noise level above, a Δκ of 20° is real.

        ## PDF report and export

        **Report and export** builds a PDF of the sections you choose. Every page has a border, a running header with the
        structure ID, and a page number. The first page gives the key numbers in boxes and the findings worth a second look.
        Each section then opens with a short *How to read this* note, followed by its figures, each with a caption, and its
        tables, with clear rules between rows and columns. Text is justified; long tables show their first rows and point to
        the full table in the Excel workbook. **All tables** downloads every table of the run as one Excel workbook, and
        **Everything in one ZIP** adds the CSV files, a summary, the 3D scene, the PDF report and one coordinate file per chain.

        ## Notes and Limitations

        These are properties of the methods themselves, not missing features:

        - **Hydrogen positions** are not in most crystal structures. Hydrogen bonds from Ser, Thr, Tyr, Lys and Cys, whose
          hydrogens can rotate, are judged from heavy atoms and are marked as such.
        - **Pockets** are geometric. They show where a ligand could fit, not whether one binds; in oligomers a large central
          cavity can rank first.
        - **Elastic network models** describe the shape's preferred directions of motion, not their size or timescale.
        - **B-factors** mix motion with disorder and refinement choices; they are not comparable between structures, which is
          why ProFA normalises them within each chain. For NMR and predicted models they carry no experimental meaning.
        - **pLDDT and PAE** are AlphaFold's own confidence estimates, not measurements.
        - **The κ reference** comes from high-resolution crystal structures. A flagged angle is rare, not necessarily wrong:
          strained residues at active sites are real. Check flags against the electron density.
        - **Convex-hull area** is the area of a wrapping surface, not solvent accessibility; use SASA for exposure.
        - **Sequence properties** of a structure describe the deposited construct, which may differ from the natural protein
          (tags, truncations, mutations).

        ## Light and dark

        ProFA starts in your system's theme. The **Theme** switch at the foot of the sidebar has three buttons: **System**
        (monitor icon) follows your computer's setting, **Light** (sun) and **Dark** (moon) fix the theme. The change is
        instant, keeps any structure you have loaded, and is remembered in this browser. Clicking the **ProFA logo** at the
        top of the sidebar clears everything and returns to the Start page. ProFA works on any screen size, from small
        laptops to large monitors, with the sidebar open or closed.

        ## Worked example

        Fetch **1J7W**: 4 chains, 574 residues and 4,809 atoms; radius of gyration (all atoms) 23.68 Å; 566 Cα angles with a
        mean of 95.09°; molecular weight 62.20 kDa; pI 7.44. Fetch **1HSG** and open **Ligands and pockets**: the inhibitor MK1
        sits in pocket 1 and is 89% buried. In **Compare structures**, open the adenylate kinase pair (4AKE and 1AKE): TM-score
        0.684 and Cα RMSD 7.1 Å, and four of the six largest Δκ (Ile29, Gly46, Ile120, Val142) lie in or at the edges of the
        NMP-binding (residues 30–59) and LID (122–159) domains, which close over the inhibitor.

        ## Troubleshooting

        - *Could not read the file*: check it is PDB or mmCIF and complete; compressed files must end in .gz.
        - *Fetch fails*: check the ID; a UniProt accession needs a model in AlphaFold DB.
        - *The 3D viewer is blank*: it needs WebGL; try another browser or update the graphics driver.
        - *A large structure is slow*: the elastic network models and pocket search grow with size; every analysis still runs.
        """)
        st.markdown("---")
        st.markdown("""
## Contact

For questions about ProFA, feedback, or to report a problem, please contact:

<p>
<strong>Vivek Adhikary</strong> (lead developer of ProFA)<br>
E-mail: vivek.adhikary.2002@gmail.com
</p>

<p>
<strong>Pragatheeskumar M</strong> (co-developer of ProFA)<br>
E-mail: pragatheeskumar.m29@gmail.com
</p>

<p>
<strong>Dr. Arnold Emerson Isaac</strong> (corresponding author)<br>
School of Bio Sciences and Technology<br>
Vellore Institute of Technology (VIT), Vellore, Tamil Nadu, India<br>
E-mail: iarnoldemerson@vit.ac.in
</p>

ProFA is open-source software released under the MIT License. The source code is available at
<a href="https://github.com/VivekAdhikary02/ProFA" target="_blank">github.com/VivekAdhikary02/ProFA</a>.
""", unsafe_allow_html=True)
