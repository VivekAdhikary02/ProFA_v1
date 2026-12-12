# ProFA

**ProFA** is a Streamlit web server for protein structure analysis
centred on the Cα virtual bond angle κ, with a full set of structural, validation and physicochemical analyses around it.

- Live server: https://profastructureanalyzer.streamlit.app/
- Source code: https://github.com/VivekAdhikary02/ProFA
- Licence: MIT (see `LICENSE`)

## What it does

| Area | Analyses |
|---|---|
| Input | Legacy PDB and PDBx/mmCIF (plain or gzip), fetch by PDB ID (RCSB) or UniProt accession (AlphaFold DB, with PAE), any model of a multi-model file, chain-break detection |
| Cα virtual geometry | κ (CA(i−1)–CA(i)–CA(i+1)) and τ for every residue, the ten smallest angles, reference percentiles against 215,403 residues of the MolProbity Top8000 set by residue type and secondary structure, flags for unusual angles, angle profile and κ–τ map |
| Backbone | DSSP secondary structure (NumPy implementation), Ramachandran evaluation with MolProbity Top8000 contours, cis peptides, Cβ deviation |
| Interactions | Hydrogen bonds, salt bridges, disulfides, aromatic and cation–π pairs, hydrophobic clusters |
| Surfaces | Shrake–Rupley SASA with ProtOr radii (identical to FreeSASA) and relative exposure, contact maps, relative contact order, chain interfaces with buried surface area |
| Quality and flexibility | B-factors, pLDDT bands and PAE for AlphaFold models, Gaussian and anisotropic network models |
| Ligands and pockets | Binding-site residues and contact types, ligand burial, grid-based pocket prediction, HETATM records |
| Shape and sequence | Rg, convex-hull area, gyration-tensor shape descriptors; composition, Lehninger residue classes, molecular weight and Bjellqvist pI of the deposited sequence, ProtParam values, hydropathy and charge profiles |
| Comparison and ensembles | TM-score superposition with per-residue Δκ and Δτ; RMSF, κ spread and pairwise RMSD across models |
| 3D | Mol* viewer (bundled) with MolViewSpec scenes: 7 representations, 15 colourings, κ drawn as labelled arcs, residue focus, image and scene export |
| Output | Results workspace with linked plots, batch summary, PDF report, Excel workbook and ZIP export |

## Validation

Every analysis was checked against an independent program; the reference outputs are stored in `tests/reference/` and the
comparisons run with the test suite. In short: secondary structure matches mkdssp 4.6.1 on every residue tested; Ramachandran
verdicts match MolProbity on all 1,910 test residues; Cβ deviations match MolProbity exactly; GNM/ANM match ProDy; shape
descriptors and RMSF match MDTraj; TM-scores agree with US-align within 0.004; SASA is identical to FreeSASA and buried
surface areas agree within 2%; contact maps and ligand sites are identical to MDTraj and gemmi.

## Installation

ProFA needs Python 3.11, 3.12 or 3.13. With [uv](https://docs.astral.sh/uv/):

    uv sync
    uv run streamlit run app.py

Or with pip:

    pip install -e .
    streamlit run app.py

Run the tests with `uv run pytest` (about 2 minutes; set `PROFA_NETWORK=1` to include the download test).

## Project structure

```
app.py                      Streamlit entry point (home page, options, results workspace)
static/fonts/                Atkinson Hyperlegible Next, IBM Plex Sans (Greek) and Mono (SIL OFL), served to the app
.streamlit/config.toml      Light and dark themes, fonts and server settings
profa/
  io/                       Loading (PDB, mmCIF, gzip), validation, fetching from RCSB and AlphaFold DB
  core/                     Structure data model and coordinate export
  analysis/                 All analyses (angles, ca_geometry, distances, geometry, secondary, ramachandran,
                            surface, contacts, interactions, interfaces, quality, cbeta, flexibility,
                            shape, ligands, pockets, compare, ensemble, sequence, sequence_extras,
                            batch, pipeline)
  report/                   Tables, PDF report builder, ZIP export
  ui/                       Design layer, plots, pages and sections, guide, home page, 3D viewer and MolViewSpec scenes
    components/molviewer/   Bundled Mol* viewer (MIT) and the Streamlit component page
  data/                     Top8000 reference data (CC BY 4.0), amino-acid models and facts for the Start page
tools/                      Builders of the reference data and of the validation outputs
tests/                      Test suite, test structures and reference outputs
```

## Data and third-party software

- Ramachandran contours and the reference chain list: MolProbity Top8000 (Williams et al., Protein Sci 2018;27:293–315),
  Richardson Lab, Duke University, CC BY 4.0 (`profa/data/README.md`).
- Mol* viewer 5.13.1 (Sehnal et al., Nucleic Acids Res 2021;49:W431–W437), MIT licence, bundled unchanged.
- Atkinson Hyperlegible Next (Braille Institute), SIL Open Font License 1.1 (`static/fonts/OFL-Atkinson-Hyperlegible-Next.txt`).
- IBM Plex Sans and IBM Plex Mono, SIL Open Font License 1.1 (`static/fonts/OFL-IBM-Plex.txt`).

## Licence

ProFA is released under the MIT License. See the `LICENSE` file for the full text.

## Contact

For questions about ProFA, please contact the corresponding author, Arnold Emerson Isaac (iarnoldemerson@vit.ac.in).
