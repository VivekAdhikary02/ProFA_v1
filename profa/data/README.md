# Bundled reference data

| File | What it holds | Source and licence |
|---|---|---|
| `rama8000.npz` | Ramachandran contour grids for six residue classes (general, glycine, Ile/Val, pre-proline, trans-proline, cis-proline), 2-degree cells | Top8000 `rama8000-*.data` grids, https://github.com/rlabduke/reference_data, Richardson Lab, Duke University, CC BY 4.0. Williams CJ et al. Protein Sci 2018;27:293-315 |
| `ca_reference.json.gz` | C-alpha virtual bond angle (kappa) quantiles by residue type and secondary structure, and the kappa-tau density map | Built by `tools/build_ca_reference.py` from 1,177 chains of the Top8000-best_hom50 list (same source and licence) |

The grids were converted from text to NumPy arrays without changing any value.
| `amino_acids.json` | The 20 amino acids for the home page: heavy-atom 3D coordinates (RDKit ETKDG conformers, MMFF-optimised), one fact each, and per-residue values from the Cα reference (share, median κ, helix/strand/coil split) | Geometry generated with RDKit; values computed from `ca_reference.json.gz` |
