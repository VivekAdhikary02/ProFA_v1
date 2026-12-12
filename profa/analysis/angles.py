"""
Angle analysis module for protein structure characterization.
Implements bond angle and dihedral angle calculations for comprehensive geometric analysis.
"""

import math
import numpy as np
import logging
from typing import Dict, Any, Optional

from profa.core.structure_data import get_protein_ca_atoms, residue_label

logger = logging.getLogger(__name__)

# Chain-break rule. Consecutive residues are bonded when the peptide C(i)-N(i+1)
# distance is at most 2.5 A (the limit DSSP uses for a peptide bond). For C-alpha-only
# models without C and N atoms, a CA-CA step above 4.5 A is treated as a break
# (the CA-CA virtual bond is about 3.8 A, shorter for cis peptides).
MAX_PEPTIDE_CN = 2.5
MAX_CA_STEP = 4.5


def _backbone_lookup(pdb_data):
    """(chain, residue label) -> {'C': xyz, 'N': xyz} for standard residues."""
    lookup = {}
    for atom in pdb_data.get('coordinates', {}).get('atoms', []):
        if atom.get('is_standard_residue') and atom.get('atom_name') in ('C', 'N'):
            key = (atom['chain_id'], residue_label(atom))
            lookup.setdefault(key, {}).setdefault(atom['atom_name'], np.array(atom['coordinates'], dtype=float))
    return lookup


class AngleAnalyzer:
    """Class for performing angle analysis of protein structures"""
    
    def __init__(self):
        """Initialize the angle analyzer"""
        self.angle_types = {
            'bond_angles': 'Consecutive CA atom bond angles',
            'dihedral_angles': 'Phi and psi backbone dihedral angles'
        }
    
    def calculate_bond_angles(self, pdb_data: Dict[str, Any], skip_chain_breaks: bool = True,
                              max_peptide_cn: float = MAX_PEPTIDE_CN,
                              max_ca_step: float = MAX_CA_STEP) -> Dict[str, Any]:
        """
        Calculate C-alpha virtual bond angles between consecutive CA atoms

        Consecutive CA atoms are bonded neighbours only when they are about
        bonded. When skip_chain_breaks is True (the version 1 default), no angle
        is computed across a chain break (see MAX_PEPTIDE_CN); breaks are
        listed in 'chain_breaks'.
        
        This method calculates the angles between consecutive CA atoms along the protein backbone,
        providing information about local backbone curvature and flexibility.
        
        Args:
            pdb_data: Parsed PDB structure data
            
        Returns:
            Dictionary containing bond angle analysis results
        """
        
        try:
            results = {
                'bond_angles': [],
                'angle_statistics': {},
                'smallest_angles': [],
                'chain_analysis': {},
                'chain_breaks': [],
                'skipped_angles': 0,
                'skip_chain_breaks': skip_chain_breaks,
                'max_peptide_cn': max_peptide_cn,
                'max_ca_step': max_ca_step,
                'method': 'Consecutive CA Bond Angle Analysis',
                'description': 'Angles between consecutive CA atoms indicating backbone curvature'
            }
            
            coordinates = pdb_data.get('coordinates', {})
            atoms = coordinates.get('atoms', [])
            
            if not atoms:
                return results
            
            # Protein CA atoms of standard residues, grouped by chain and
            # sorted by residue number (shared with the distance module)
            ca_atoms_by_chain = {
                chain_id: [
                    {
                        'residue_id': residue_label(atom),
                        'residue_name': atom['residue_name'],
                        'coordinates': atom['coordinates']
                    }
                    for atom in chain_atoms
                ]
                for chain_id, chain_atoms in get_protein_ca_atoms(pdb_data).items()
            }
            
            all_angles = []
            backbone = _backbone_lookup(pdb_data)
            
            # Calculate angles for each chain
            for chain_id, ca_atoms in ca_atoms_by_chain.items():
                if len(ca_atoms) < 3:
                    continue
                
                chain_angles = []

                # Chain breaks between consecutive CA atoms (see MAX_PEPTIDE_CN)
                is_break = []
                for k in range(len(ca_atoms) - 1):
                    ca_step = float(np.linalg.norm(np.array(ca_atoms[k + 1]['coordinates']) - np.array(ca_atoms[k]['coordinates'])))
                    c_atom = backbone.get((chain_id, ca_atoms[k]['residue_id']), {}).get('C')
                    n_atom = backbone.get((chain_id, ca_atoms[k + 1]['residue_id']), {}).get('N')
                    cn = float(np.linalg.norm(n_atom - c_atom)) if c_atom is not None and n_atom is not None else None
                    broken = cn > max_peptide_cn if cn is not None else ca_step > max_ca_step
                    is_break.append(broken)
                    if broken:
                        results['chain_breaks'].append({
                            'chain_id': chain_id,
                            'after_residue': ca_atoms[k]['residue_id'],
                            'before_residue': ca_atoms[k + 1]['residue_id'],
                            'ca_ca_distance': ca_step,
                            'c_n_distance': cn,
                        })

                for i in range(len(ca_atoms) - 2):
                    if skip_chain_breaks and (is_break[i] or is_break[i + 1]):
                        results['skipped_angles'] += 1
                        continue
                    try:
                        # Get three consecutive CA coordinates
                        coord1 = np.array(ca_atoms[i]['coordinates'])
                        coord2 = np.array(ca_atoms[i + 1]['coordinates'])
                        coord3 = np.array(ca_atoms[i + 2]['coordinates'])
                        
                        # Calculate vectors
                        vector1 = coord2 - coord1
                        vector2 = coord3 - coord2
                        
                        # Calculate angle
                        angle = self._calculate_vector_angle(vector1, vector2)
                        
                        if angle is not None:
                            angle_data = {
                                'chain_id': chain_id,
                                'residue_center': ca_atoms[i + 1]['residue_id'],
                                'residue_name': ca_atoms[i + 1]['residue_name'],
                                # Raw angle between successive Ca-Ca vectors v1 and v2
                                'angle': angle,
                                # Reported interior Ca-Ca-Ca angle: theta = 180 - raw angle
                                'complementary_angle': 180.0 - angle
                            }
                            
                            chain_angles.append(angle_data)
                            all_angles.append(angle)
                            results['bond_angles'].append(angle_data)
                    
                    except Exception as e:
                        logger.warning(f"Error calculating bond angle for chain {chain_id}, residue {i+1}: {str(e)}")
                        continue
                
                # Store chain-specific analysis
                if chain_angles:
                    chain_angle_values = [a['complementary_angle'] for a in chain_angles]
                    results['chain_analysis'][chain_id] = {
                        'angle_count': len(chain_angles),
                        'mean_angle': np.mean(chain_angle_values),
                        'std_angle': np.std(chain_angle_values),
                        'min_angle': np.min(chain_angle_values),
                        'max_angle': np.max(chain_angle_values),
                        'smallest_10_angles': sorted(chain_angle_values)[:10]
                    }
            
            # Calculate overall statistics
            if all_angles:
                complementary_angles = [180.0 - angle for angle in all_angles]
                
                results['angle_statistics'] = {
                    'total_angles': len(all_angles),
                    'mean_angle': np.mean(complementary_angles),
                    'median_angle': np.median(complementary_angles),
                    'std_angle': np.std(complementary_angles),
                    'min_angle': np.min(complementary_angles),
                    'max_angle': np.max(complementary_angles),
                    'q25': np.percentile(complementary_angles, 25),
                    'q75': np.percentile(complementary_angles, 75)
                }
                
                # Get smallest angles overall (as in your original function)
                smallest_angles_indices = np.argsort(complementary_angles)[:10]
                results['smallest_angles'] = [results['bond_angles'][i] for i in smallest_angles_indices]
                
                # Add all angles for complete display
                results['all_angles'] = results['bond_angles']
            
            logger.info(f"Bond angle analysis completed for {len(all_angles)} angles")
            return results
            
        except Exception as e:
            logger.error(f"Bond angle analysis failed: {str(e)}")
            return {'error': str(e)}
    
    def _calculate_vector_angle(self, vector1: np.ndarray, vector2: np.ndarray) -> Optional[float]:
        """Calculate angle between two vectors"""
        
        try:
            # Calculate dot product and magnitudes
            dot_product = np.dot(vector1, vector2)
            magnitude1 = np.linalg.norm(vector1)
            magnitude2 = np.linalg.norm(vector2)
            
            if magnitude1 == 0 or magnitude2 == 0:
                return None
            
            # Calculate angle in radians
            cos_angle = dot_product / (magnitude1 * magnitude2)
            cos_angle = np.clip(cos_angle, -1.0, 1.0)  # Handle numerical errors
            angle_rad = math.acos(cos_angle)
            
            # Convert to degrees
            return math.degrees(angle_rad)
            
        except Exception:
            return None
    