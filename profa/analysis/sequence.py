"""
Sequence analysis module for protein sequence characterization.

Two sequences are kept for each protein chain: the residues modelled in the
coordinates, and the full deposited sequence (SEQRES records of a PDB file or
_entity_poly of an mmCIF file), which includes residues too disordered to model.
Composition, mass, pI and the ProtParam-style properties use the deposited
sequence when the file has one, as ExPASy ProtParam would for that sequence; the
modelled residues are reported beside them. Modified amino acids count as their
parent (selenomethionine as Met).

Implements amino acid composition, residue-class percentages, molecular
weight and isoelectric point for the protein chains of a structure.
Multi-chain structures are handled chain by chain: each chain contributes its
own peptide-bond water loss and its own N- and C-terminal groups.
"""

import logging
from typing import Any, Dict, List, Sequence

logger = logging.getLogger(__name__)

STANDARD_AAS = 'ACDEFGHIKLMNPQRSTVWY'

# Residue classes used for the physicochemical summary: the five R-group
# classes of Lehninger Principles of Biochemistry (Nelson, Cox & Hoskins,
# 8th edn, 2021). The classes are mutually exclusive and together cover all
# 20 standard amino acids. Non-standard residues (X) are reported separately.
RESIDUE_CLASSES = {
    'nonpolar_aliphatic': set('GAPVLIM'),
    'aromatic': set('FYW'),
    'polar_uncharged': set('STCNQ'),
    'positive': set('KRH'),
    'negative': set('DE'),
}
RESIDUE_CLASS_LABELS = {
    'nonpolar_aliphatic': 'Nonpolar, aliphatic',
    'aromatic': 'Aromatic',
    'polar_uncharged': 'Polar, uncharged',
    'positive': 'Positively charged',
    'negative': 'Negatively charged',
}
# Shorter labels for the metric panel
RESIDUE_CLASS_SHORT_LABELS = {
    'nonpolar_aliphatic': 'Nonpolar aliphatic',
    'aromatic': 'Aromatic',
    'polar_uncharged': 'Polar uncharged',
    'positive': 'Positive',
    'negative': 'Negative',
}

# Average masses of the free amino acids (Da), IUPAC values as tabulated in Biopython
# (Bio.Data.IUPACData.protein_weights), and of water; chain mass = sum - (n - 1) waters.
from Bio.Data.IUPACData import atom_weights as _ATOM_WEIGHTS, protein_weights as _PROTEIN_WEIGHTS
AA_MOLECULAR_WEIGHTS = {aa: _PROTEIN_WEIGHTS[aa] for aa in STANDARD_AAS}
UNKNOWN_RESIDUE_WEIGHT = 110.0   # Da, average residue mass used for unknown residues (X) + water
WATER_WEIGHT = 2 * _ATOM_WEIGHTS['H'] + _ATOM_WEIGHTS['O']   # 18.01528 Da

# pKa values of the Bjellqvist scale, as used by ExPASy ProtParam and Compute pI/Mw:
#   Bjellqvist B et al. Electrophoresis 1993;14:1023-31 (doi:10.1002/elps.11501401163)
#   Bjellqvist B et al. Electrophoresis 1994;15:529-39 (doi:10.1002/elps.1150150171)
# The pKa of a chain's N-terminal amino group depends on its first residue and the
# pKa of its C-terminal carboxyl group on its last residue.
POSITIVE_PKA = {'K': 10.0, 'R': 12.0, 'H': 5.98}
NEGATIVE_PKA = {'D': 4.05, 'E': 4.45, 'C': 9.0, 'Y': 10.0}
N_TERMINUS_PKA_DEFAULT = 7.5
C_TERMINUS_PKA_DEFAULT = 3.55
N_TERMINUS_PKA = {'A': 7.59, 'M': 7.0, 'S': 6.93, 'P': 8.36, 'T': 6.82, 'V': 7.44, 'E': 7.7}
C_TERMINUS_PKA = {'D': 4.55, 'E': 4.75}

PI_TOLERANCE = 1e-4   # pH units


def _class_sum_check():
    """All 20 standard amino acids belong to exactly one class."""
    assigned = [aa for members in RESIDUE_CLASSES.values() for aa in members]
    assert sorted(assigned) == sorted(STANDARD_AAS), "Residue classes must partition the 20 amino acids"


_class_sum_check()


class SequenceAnalyzer:
    """Class for performing sequence analysis of protein structures"""

    def extract_sequences(self, pdb_data: Dict[str, Any], loaded=None) -> List[Dict[str, Any]]:
        """
        Protein sequences per chain: the modelled residues ('sequence'), the deposited
        sequence where the file gives one ('deposited'), and the one analysed ('analysed':
        deposited if available, otherwise modelled).
        """

        try:
            sequences = []
            deposited = deposited_sequences(loaded.text, loaded.fmt) if loaded is not None and getattr(loaded, 'text', None) else {}

            for chain in pdb_data.get('chains', []):
                if chain.get('chain_type') == 'Protein' and chain.get('sequence'):
                    dep = deposited.get(chain['chain_id'])
                    analysed = dep or chain['sequence']
                    sequences.append({
                        'chain_id': chain['chain_id'],
                        'sequence': chain['sequence'],
                        'deposited': dep,
                        'analysed': analysed,
                        'source': 'deposited sequence' if dep else 'modelled residues',
                        'length': len(analysed),
                        'modelled': len(chain['sequence']),
                        'molecular_weight': self.chain_molecular_weight(analysed),
                        'modelled_molecular_weight': self.chain_molecular_weight(chain['sequence']),
                        'modified_residues': chain.get('modified_residues', []),
                        'first_residue': chain.get('first_residue', 1),
                        'last_residue': chain.get('last_residue', len(chain['sequence']))
                    })

            logger.info(f"Extracted {len(sequences)} protein sequences")
            return sequences

        except Exception as e:
            logger.error(f"Sequence extraction failed: {str(e)}")
            return []

    def analyze_composition(self, sequence: str) -> Dict[str, int]:
        """Count each of the 20 standard amino acids (X for any other residue)"""

        composition = {aa: sequence.count(aa) for aa in STANDARD_AAS}

        unknown_count = sum(1 for aa in sequence if aa not in STANDARD_AAS)
        if unknown_count > 0:
            composition['X'] = unknown_count

        return composition

    def residue_class_counts(self, composition: Dict[str, int]) -> Dict[str, int]:
        """Counts of residues in each class of RESIDUE_CLASSES"""

        counts = {name: sum(composition.get(aa, 0) for aa in members)
                  for name, members in RESIDUE_CLASSES.items()}
        # Non-standard residues belong to no class and are reported separately
        counts['nonstandard'] = composition.get('X', 0)
        return counts

    def analyze_physicochemical(self, chain_sequences: Sequence[str]) -> Dict[str, Any]:
        """
        Whole-structure composition and properties from all protein chains.

        Composition and residue classes use all residues of all chains;
        molecular weight is the sum of per-chain masses and the isoelectric
        point includes the N- and C-terminus of every chain.
        """

        chain_sequences = [seq for seq in chain_sequences if seq]
        all_residues = ''.join(chain_sequences)
        total_residues = len(all_residues)

        composition = self.analyze_composition(all_residues)
        class_counts = self.residue_class_counts(composition)

        def percent(count):
            return (count / total_residues * 100) if total_residues > 0 else 0.0

        properties = {
            'total_residues': total_residues,
            'chain_count': len(chain_sequences),
            'molecular_weight': self.molecular_weight(chain_sequences),
            'isoelectric_point': self.isoelectric_point(chain_sequences),
        }
        for name, count in class_counts.items():
            properties[f'{name}_count'] = count
            properties[f'{name}_residues'] = percent(count)

        return {
            'amino_acid_composition': composition,
            'composition_percentages': {aa: percent(c) for aa, c in composition.items()},
            'residue_class_counts': class_counts,
            'properties': properties,
        }

    @staticmethod
    def chain_molecular_weight(sequence: str) -> float:
        """MW of one polypeptide chain: sum of free amino-acid masses - (n - 1) waters"""

        total_weight = sum(AA_MOLECULAR_WEIGHTS.get(aa, UNKNOWN_RESIDUE_WEIGHT) for aa in sequence)
        if len(sequence) > 1:
            total_weight -= (len(sequence) - 1) * WATER_WEIGHT
        return total_weight

    def molecular_weight(self, chain_sequences: Sequence[str]) -> float:
        """Total MW of all chains: sum of per-chain molecular weights"""
        return sum(self.chain_molecular_weight(seq) for seq in chain_sequences if seq)

    @staticmethod
    def net_charge(chain_sequences: Sequence[str], ph: float) -> float:
        """Net charge at a given pH (Henderson-Hasselbalch, Bjellqvist pKa values).

        Every chain contributes its own N- and C-terminal groups, whose pKa
        values depend on the first and last residue of that chain.
        """

        charge = 0.0
        for sequence in (seq for seq in chain_sequences if seq):
            n_pka = N_TERMINUS_PKA.get(sequence[0], N_TERMINUS_PKA_DEFAULT)
            c_pka = C_TERMINUS_PKA.get(sequence[-1], C_TERMINUS_PKA_DEFAULT)
            charge += 1 / (1 + 10 ** (ph - n_pka))
            charge -= 1 / (1 + 10 ** (c_pka - ph))
            for aa in sequence:
                if aa in POSITIVE_PKA:
                    charge += 1 / (1 + 10 ** (ph - POSITIVE_PKA[aa]))
                elif aa in NEGATIVE_PKA:
                    charge -= 1 / (1 + 10 ** (NEGATIVE_PKA[aa] - ph))

        return charge

    def isoelectric_point(self, chain_sequences: Sequence[str]) -> float:
        """pH at which the net charge is zero, by bisection over pH 0-14"""

        if not any(chain_sequences):
            return 0.0

        ph_low, ph_high = 0.0, 14.0
        while ph_high - ph_low > PI_TOLERANCE:
            ph_mid = (ph_low + ph_high) / 2
            if self.net_charge(chain_sequences, ph_mid) > 0:
                ph_low = ph_mid
            else:
                ph_high = ph_mid

        return (ph_low + ph_high) / 2


def deposited_sequences(text: str, fmt: str) -> Dict[str, str]:
    """{author chain ID: one-letter sequence} from SEQRES (PDB) or _entity_poly (mmCIF); {} when absent."""
    from profa.core.structure_data import one_letter
    out: Dict[str, str] = {}
    try:
        if fmt == 'mmcif':
            import io
            from Bio.PDB.MMCIF2Dict import MMCIF2Dict
            d = MMCIF2Dict(io.StringIO(text))
            as_list = lambda v: v if isinstance(v, list) else [v]
            types = as_list(d.get('_entity_poly.type', []))
            seqs = as_list(d.get('_entity_poly.pdbx_seq_one_letter_code_can', []))
            strands = as_list(d.get('_entity_poly.pdbx_strand_id', []))
            for t, sq, ids in zip(types, seqs, strands):
                if not str(t).startswith('polypeptide'):
                    continue
                seq = ''.join(str(sq).split()).upper()
                for ch in str(ids).split(','):
                    out[ch.strip()] = seq
        else:
            res: Dict[str, List[str]] = {}
            for line in text.splitlines():
                if line.startswith('SEQRES'):
                    res.setdefault(line[11], []).extend(line[19:].split())
            for ch, names in res.items():
                seq = ''.join(one_letter(n) for n in names)
                if seq and seq.count('X') < len(seq) / 2:          # skip nucleic-acid chains
                    out[ch] = seq
    except Exception as exc:
        logger.warning(f"Deposited sequence not read: {exc}")
    return out
