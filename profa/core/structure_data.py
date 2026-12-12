"""
ProFA's internal structure dictionary ("pdb_data"), built from one model of a
LoadedStructure. The extraction rules are those of the current build, so every
validated value is reproduced; the only change is that the model can be chosen
and the input may be PDB or mmCIF.
"""

from __future__ import annotations

from typing import Any, Dict, List, Optional

from profa.io.loader import LoadedStructure

AA_THREE_TO_ONE = {
    'ALA': 'A', 'ARG': 'R', 'ASN': 'N', 'ASP': 'D', 'CYS': 'C',
    'GLN': 'Q', 'GLU': 'E', 'GLY': 'G', 'HIS': 'H', 'ILE': 'I',
    'LEU': 'L', 'LYS': 'K', 'MET': 'M', 'PHE': 'F', 'PRO': 'P',
    'SER': 'S', 'THR': 'T', 'TRP': 'W', 'TYR': 'Y', 'VAL': 'V'
}
# Modified amino acids that are part of the polypeptide (HETATM records in PDB and mmCIF files), with the
# standard residue they derive from (the parent named in the wwPDB Chemical Component Dictionary). They are
# kept in the chain under their own name; the parent gives the one-letter code and the reference statistics.
MODIFIED_PARENT = {
    'MSE': 'MET', 'FME': 'MET', 'MED': 'MET',
    'SEP': 'SER', 'SAC': 'SER', 'OAS': 'SER', 'DSN': 'SER',
    'TPO': 'THR', 'DTH': 'THR',
    'PTR': 'TYR', 'TYS': 'TYR', 'DTY': 'TYR',
    'CSO': 'CYS', 'CSD': 'CYS', 'CSS': 'CYS', 'OCS': 'CYS', 'CME': 'CYS', 'CSX': 'CYS', 'CAS': 'CYS', 'CMT': 'CYS',
    'SCH': 'CYS', 'SMC': 'CYS', 'DCY': 'CYS',
    'HYP': 'PRO', 'DPR': 'PRO',
    'KCX': 'LYS', 'MLY': 'LYS', 'M3L': 'LYS', 'MLZ': 'LYS', 'ALY': 'LYS', 'LLP': 'LYS', 'KPI': 'LYS', 'DLY': 'LYS',
    'PCA': 'GLU', 'CGU': 'GLU', 'DGL': 'GLU',
    'NEP': 'HIS', 'HIC': 'HIS', 'MHS': 'HIS', 'DHI': 'HIS',
    'MEN': 'ASN', 'DSG': 'ASN',
    'AGM': 'ARG', 'DAR': 'ARG',
    'DAL': 'ALA', 'DLE': 'LEU', 'MLE': 'LEU', 'NLE': 'LEU', 'DVA': 'VAL', 'MVA': 'VAL', 'DIL': 'ILE',
    'DPN': 'PHE', 'DTR': 'TRP', 'TRQ': 'TRP', 'TRO': 'TRP', 'DAS': 'ASP', 'DGN': 'GLN',
}
NUCLEIC = {'A', 'T', 'G', 'C', 'U', 'DA', 'DT', 'DG', 'DC', 'DU'}


def parent_name(resname: str) -> str:
    """Standard residue name for a residue (itself if standard, its parent if a known modified residue)."""
    return MODIFIED_PARENT.get(resname, resname)


def one_letter(resname: str) -> str:
    return AA_THREE_TO_ONE.get(parent_name(resname), 'X')


def is_polymer_residue(residue) -> bool:
    """ATOM-record residues, and known modified amino acids with a C-alpha (selenomethionine, phosphoserine...)."""
    het = residue.get_id()[0]
    return het == ' ' or (residue.get_resname() in MODIFIED_PARENT and 'CA' in residue)
BACKBONE = {'N', 'CA', 'C', 'O'}


def chain_type(residues) -> str:
    names = {parent_name(res.get_resname()) for res in residues}
    protein = len(names & set(AA_THREE_TO_ONE))
    nucleic = len(names & NUCLEIC)
    if protein > nucleic:
        return 'Protein'
    if nucleic > 0:
        return 'Nucleic Acid'
    return 'Unknown'


def build_pdb_data(loaded: LoadedStructure, model_index: int = 0) -> Dict[str, Any]:
    """Structure dictionary for one model (default: the first)."""
    models = list(loaded.structure)
    model = models[model_index]
    data: Dict[str, Any] = dict(loaded.metadata)

    chains: List[Dict[str, Any]] = []
    for chain in model:
        protein_residues = [r for r in chain.get_residues() if is_polymer_residue(r)]
        if not protein_residues:
            continue
        numbers = [r.get_id()[1] for r in protein_residues]
        chains.append({
            'chain_id': chain.get_id(),
            'length': len(protein_residues),
            'first_residue': min(numbers),
            'last_residue': max(numbers),
            'chain_type': chain_type(protein_residues),
            'residue_names': [r.get_resname() for r in protein_residues],
            'sequence': ''.join(one_letter(r.get_resname()) for r in protein_residues),
            'modified_residues': [f"{r.get_resname()}{r.get_id()[1]}{r.get_id()[2].strip()}" for r in protein_residues
                                  if r.get_resname() in MODIFIED_PARENT],
        })
    data['chains'] = chains

    atoms: List[Dict[str, Any]] = []
    stats = {'total_atoms': 0, 'total_residues': 0, 'total_chains': 0, 'ca_atoms': 0, 'backbone_atoms': 0}
    stats['total_chains'] = len(list(model.get_chains()))
    for chain in model:
        chain_id = chain.get_id()
        for residue in chain:
            hetflag, number, icode = residue.get_id()
            standard = is_polymer_residue(residue)
            if standard:
                stats['total_residues'] += 1
            for atom in residue:
                stats['total_atoms'] += 1
                if standard and atom.get_name() == 'CA':
                    stats['ca_atoms'] += 1
                if standard and atom.get_name() in BACKBONE:
                    stats['backbone_atoms'] += 1
                atoms.append({
                    'chain_id': chain_id,
                    'residue_id': number,
                    'insertion_code': icode.strip(),
                    'residue_name': residue.get_resname(),
                    'is_standard_residue': standard,
                    'is_water': residue.get_resname() in ('HOH', 'WAT', 'DOD'),
                    'atom_name': atom.get_name(),
                    'atom_serial': atom.get_serial_number(),
                    'coordinates': atom.get_coord().tolist(),
                    'bfactor': atom.get_bfactor(),
                    'occupancy': atom.get_occupancy(),
                    'element': atom.element if getattr(atom, 'element', None) else atom.get_name()[0],
                })
    data['coordinates'] = {'atoms': atoms, 'residues': [], 'chains': []}
    data.update(stats)
    data['model_count'] = len(models)
    data['model_index'] = model_index
    data['model_id'] = model.get_id()
    data['source_format'] = loaded.fmt
    data['source'] = loaded.source
    return data


def residue_label(atom: Dict[str, Any]) -> str:
    """Residue number with insertion code, e.g. '52' or '52A'."""
    return f"{atom.get('residue_id', '')}{atom.get('insertion_code', '')}"


def get_protein_ca_atoms(pdb_data: Dict[str, Any], chain_id: Optional[str] = None) -> Dict[str, List[Dict[str, Any]]]:
    """
    CA atoms of standard residues in protein chains, grouped by chain in the order of the file, which is
    the order along the chain. Sorting by number would put 184 before 184A, but in insertion-code numbering
    (chymotrypsin-family proteases, antibodies) the inserted residue comes first, so file order is kept.
    """
    protein_chains = {c['chain_id'] for c in pdb_data.get('chains', []) if c.get('chain_type') == 'Protein'}
    if chain_id is not None:
        protein_chains &= {chain_id}
    by_chain: Dict[str, List[Dict[str, Any]]] = {}
    for atom in pdb_data.get('coordinates', {}).get('atoms', []):
        if (atom.get('atom_name') == 'CA' and atom.get('is_standard_residue', False)
                and atom.get('chain_id') in protein_chains and atom.get('coordinates') is not None):
            by_chain.setdefault(atom['chain_id'], []).append(atom)
    for ch, chain_atoms in by_chain.items():          # one CA per residue (first one met, as elsewhere in ProFA)
        seen, keep = set(), []
        for a in chain_atoms:
            key = (a.get('residue_id', 0), a.get('insertion_code', ''))
            if key not in seen:
                seen.add(key); keep.append(a)
        by_chain[ch] = keep
    return by_chain
