# Changelog

## 1.0.0 (2026), first release

ProFA 1.0.0 is the first released version. It replaces the development builds, whose changes are folded in below.

### Input
- Legacy PDB and PDBx/mmCIF files, plain or gzip-compressed; fetching by PDB ID (RCSB PDB) or UniProt accession (AlphaFold DB, with the predicted aligned error).
- Any model of a multi-model file can be analysed; ensembles are compared across all models.
- Residues with insertion codes (184A, 188A in chymotrypsin numbering, antibody CDRs) are kept in chain order, as in the file.
- Chain breaks are detected from the peptide C–N distance (above 2.5 Å, or Cα–Cα above 4.5 Å for Cα-only models), and Cα virtual angles across breaks are skipped by default.
- Choice of atoms for the radius of gyration and convex-hull area (all, no water, protein, protein heavy atoms, Cα).
- Record-level validation of PDB files; blank occupancy or B-factor fields accepted.

### Cα virtual geometry
- Cα virtual bond angle κ (CA(i−1)–CA(i)–CA(i+1), reported as the Bond Angle) for every residue, with summary statistics and the ten smallest angles.
- Cα virtual torsion τ (CA(i−1)–CA(i)–CA(i+1)–CA(i+2)).
- Reference percentiles from 215,403 residues of 1,177 MolProbity Top8000 chains (B < 30, occupancy 1), by residue type and three-state secondary structure, and a κ–τ density map (glycine and other residues separately).
- Flags for compressed, extended and rare κ–τ combinations, with an adjustable percentile range.
- Angle profile with a secondary-structure track, κ–τ map, and the ten smallest angles annotated with secondary structure, percentile and flag.

### Backbone and validation
- DSSP secondary structure (Kabsch and Sander 1983) implemented in NumPy; identical to mkdssp 4.6.1 on every residue of the test set (3,016 residues, 11 structures).
- Ramachandran evaluation with the MolProbity Top8000 contours for six residue classes; identical verdicts to MolProbity on all 1,910 test residues. Cis peptides listed.
- Cβ deviation as in MolProbity (identical to 0.0001 Å).

### Interactions, surfaces and interfaces
- Hydrogen bonds (DSSP energy for the backbone; placed hydrogens with Baker–Hubbard criteria, or heavy-atom geometry for rotatable donors), salt bridges, disulfides, aromatic and cation–π pairs, hydrophobic clusters.
- Shrake–Rupley solvent accessible surface area with ProtOr radii and 200 points per atom, identical to FreeSASA, and relative exposure (Tien et al. 2013), contact maps, relative contact order (Plaxco et al. 1998), inter-chain contacts.
- Chain interfaces with buried surface area and interface residues.

### Quality, flexibility, ligands and shape
- B-factor profiles and normalised B; pLDDT bands and PAE maps for AlphaFold models.
- Gaussian network model (fluctuations, cross-correlations, hinges) and anisotropic network model (slow modes); identical to ProDy.
- Ligand environment: binding-site residues, polar, hydrophobic, ionic and metal contacts, and ligand burial.
- Pocket prediction by grid buriedness (LIGSITE-style).
- Shape descriptors from the gyration tensor (asphericity, acylindricity, relative shape anisotropy), Rg compared with 2.2·N^0.38 Å, maximum dimension.

### Sequence and physicochemical properties
- Composition and the five R-group classes of Lehninger Principles of Biochemistry (8th edition).
- Sequence properties of each chain's deposited sequence (SEQRES or entity_poly), so unmodelled residues count; modified amino acids (selenomethionine, phosphoserine and others) count as their parent residue throughout ProFA. Molecular weight from IUPAC average masses as the sum of per-chain masses; isoelectric point with the Bjellqvist pKa scale used by ExPASy ProtParam, with the termini of every chain.
- GRAVY, instability index, aliphatic index, aromaticity, extinction coefficients, hydropathy profile and net charge against pH.

### Comparison, ensembles and batch
- Comparison of two structures: sequence-based residue pairing, TM-score superposition (within 0.004 of US-align), RMSD, and per-residue Cα shift, Δκ and Δτ.
- Ensembles: RMSF after iterative superposition, spread of κ across models, pairwise RMSD, most central model.
- Batch summary for any number of structures, as CSV or Excel.

### Accuracy and size
- Every reported value checked against an independent program (MDTraj, mkdssp, MolProbity, FreeSASA, ProDy, US-align, Biopython) in a 76-test suite; see the Guide's table.
- No size limits: sparse solvers for the network models (identical results), binned contact and correlation maps for large structures, an adaptive pocket grid and an unlimited batch.

### Interface
- New design: Atkinson Hyperlegible Next for text (with IBM Plex Sans for Greek letters), both bundled so the app works offline; 17 px body text; a cool light palette and a navy dark palette, with rose reserved for Cα angles; light and dark follow the system setting, with a System / Light / Dark switch (with icons) in the sidebar and no top-right menu; the logo returns to a fresh Start page. Body text is justified and the contents of result boxes are centred.
- Sidebar navigation: Start, Compare structures, Batch summary and Guide, then one page per result (Overview, 3D viewer, Cα angles, Backbone, Interactions, Surfaces and interfaces, Quality and flexibility, Ligands and pockets, Geometry and distances, Sequence, Ensemble, Report and export), with the loaded structure's card.
- Start page opens on all twenty amino acids turning in 3D (heavy atoms, Cα ringed); clicking one opens a card with a fact and its numbers in the Top8000 reference (share of residues, median κ, helix/strand/coil split). Below it: a load panel, a slowly turning live 3D example and an interactive κ explainer; a setup page with the structure summary and grouped options.
- Compare structures offers four tested example pairs (adenylate kinase, calmodulin, HIV-1 and HIV-2 protease, haemoglobin) and explains how the comparison works and how to read TM-score, RMSD and Δκ; Batch summary has an example set and shows what the table contains; the setup page shows what one run computes; the Guide opens with a map of the tool.
- Cα angle labels in 3D name the residue (for example "Trp 6  κ 85.6°"), are bold on an opaque panel, sit in front of the cartoon and scale with the size of the protein.
- Every results page carries the structure's angle fingerprint: all its κ values in sequence order, drawn as a line that traces itself, with unusual angles marked.
- Short, purposeful motion: readout strips sweep once when a page opens, findings appear in turn, the logo's κ arc redraws itself, the loading screen narrates each analysis step, and buttons respond to hover. All motion stops when the system asks for reduced motion.
- Every page opens with a title, one-line description and the structure's details; key values appear in readout strips; tables and buttons follow one style.
- Mol* 3D viewer bundled with the app: seven representations, fifteen colourings, Cα virtual angles drawn as arcs whose labels stay on top of the model in every pose, residue focus and click-to-inspect, image and MolViewSpec scene export.
- Plots linked to the 3D viewer; interactive Plotly figures in matching light and dark templates.

### Reports and export
- PDF report with selectable sections: a page border, running header and page numbers; key numbers first; each section opens with a note on how to read it, then its figures and tables with visible rules; justified text.
- Excel workbook of all tables and a ZIP with every table, the summary, the report, the 3D scene and per-chain coordinate files.
- Per-chain PDB or mmCIF export, HETATM export, FASTA sequences.

### Licensing and data
- MIT License. Bundled Top8000 reference data (CC BY 4.0, Richardson Lab, Duke University) and Mol* (MIT).
