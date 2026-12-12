"""
Structural analysis module for protein structure characterization.

Reports two whole-structure geometric descriptors computed over all atoms of
the analysed model (protein, hetero groups and water):

* radius of gyration about the unweighted geometric centroid
* convex-hull surface area (not a solvent-accessible surface area)
"""

import logging
from typing import Any, Dict

import numpy as np
from scipy.spatial import ConvexHull

logger = logging.getLogger(__name__)

# Parameters of the atom-count approximation used when no hull can be built
FALLBACK_ATOMIC_RADIUS = 2.0   # Angstrom
FALLBACK_PACKING_FACTOR = 0.7


ATOM_SETS = {
    'all': 'All atoms of the model (protein, heteroatoms and water)',
    'no_water': 'All atoms except water',
    'protein': 'Protein atoms only (standard residues of protein chains)',
    'protein_heavy': 'Protein heavy atoms only (no hydrogen or deuterium)',
    'ca': 'C-alpha atoms only',
}


def select_atoms(pdb_data: Dict[str, Any], atom_set: str = 'all'):
    """Atoms of the analysed model that belong to the chosen atom set."""
    if atom_set not in ATOM_SETS:
        raise ValueError(f"Unknown atom set '{atom_set}'")
    atoms = pdb_data.get('coordinates', {}).get('atoms', [])
    if atom_set == 'all':
        return atoms
    if atom_set == 'no_water':
        return [a for a in atoms if a.get('residue_name') not in ('HOH', 'WAT', 'DOD')]
    protein_chains = {c['chain_id'] for c in pdb_data.get('chains', []) if c.get('chain_type') == 'Protein'}
    protein = [a for a in atoms if a.get('is_standard_residue') and a.get('chain_id') in protein_chains]
    if atom_set == 'protein':
        return protein
    if atom_set == 'protein_heavy':
        return [a for a in protein if str(a.get('element', '')).upper() not in ('H', 'D')]
    return [a for a in protein if a.get('atom_name') == 'CA']


class StructuralAnalyzer:
    """Class for performing geometric analysis of protein structures"""

    def analyze_geometry(self, pdb_data: Dict[str, Any], atom_set: str = 'all') -> Dict[str, Any]:
        """
        Calculate geometric properties of the protein structure

        Args:
            pdb_data: Parsed PDB structure data

        Returns:
            Dictionary containing geometric analysis results
        """

        try:
            results = {
                'radius_of_gyration': 0.0,
                'surface_area': 0.0,
                'surface_area_method': 'convex hull',
                'geometric_centroid': [0.0, 0.0, 0.0],
                'atom_count': 0,
                'method': 'Geometric Calculations',
                'atom_set': atom_set,
                'atom_set_label': ATOM_SETS.get(atom_set, atom_set),
            }

            atoms = select_atoms(pdb_data, atom_set)

            if not atoms:
                return results

            coords = np.array([atom['coordinates'] for atom in atoms], dtype=float)
            results['atom_count'] = len(coords)

            # Unweighted geometric centroid (arithmetic mean of coordinates)
            geometric_centroid = np.mean(coords, axis=0)
            results['geometric_centroid'] = geometric_centroid.tolist()

            # Radius of gyration: Rg = sqrt( (1/N) * sum |r_i - r_c|^2 )
            centered_coords = coords - geometric_centroid
            results['radius_of_gyration'] = float(np.sqrt(np.mean(np.sum(centered_coords ** 2, axis=1))))

            # Convex-hull surface area (atom-count approximation if no hull)
            area, method = self._convex_hull_surface_area(coords)
            results['surface_area'] = area
            results['surface_area_method'] = method

            logger.info("Geometric analysis completed successfully")
            return results

        except Exception as e:
            logger.error(f"Geometric analysis failed: {str(e)}")
            return {'error': str(e)}

    @staticmethod
    def _atom_count_surface_area(n_atoms: int) -> float:
        """SA = 4 * pi * r^2 * N_atoms * 0.7"""
        return float(4 * np.pi * (FALLBACK_ATOMIC_RADIUS ** 2) * n_atoms * FALLBACK_PACKING_FACTOR)

    def _convex_hull_surface_area(self, coords: np.ndarray):
        """
        Area of the convex hull enclosing all atomic coordinates (SciPy/Qhull).

        If a hull cannot be constructed (fewer than four points or degenerate,
        e.g. coplanar, geometry) the atom-count approximation is returned.
        """

        if len(coords) < 4:
            return self._atom_count_surface_area(len(coords)), 'atom-count approximation'

        try:
            hull = ConvexHull(coords)
            return float(hull.area), 'convex hull'
        except Exception:
            return self._atom_count_surface_area(len(coords)), 'atom-count approximation'
