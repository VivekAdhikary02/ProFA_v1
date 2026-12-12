"""
Record every output of the current build (the code before version 1) on the
seven validation structures, so that the version 1 code can be checked against it.

Usage: python tests/make_reference.py <path-to-current-build-repo>
"""
import gzip, json, sys
from pathlib import Path

old = Path(sys.argv[1]).resolve()
sys.path.insert(0, str(old))
from src.pdb_analyzer import PDBAnalyzer                  # noqa: E402
from src.structural_analysis import StructuralAnalyzer    # noqa: E402
from src.angle_analysis import AngleAnalyzer              # noqa: E402
from src.distance_analysis import DistanceAnalyzer        # noqa: E402
from src.sequence_analysis import SequenceAnalyzer        # noqa: E402

DATA = Path(__file__).parent / "data"
IDS = ["1CRN", "1UBQ", "1D3Z", "2LZM", "1AKE", "4HHB", "1J7W"]


def first_model_lines(text):                 # copied from the current build's app.py
    lines = []
    for line in text.split('\n'):
        if line.startswith('ENDMDL'):
            break
        lines.append(line)
    return lines


def check_hetatoms(text):                    # copied from the current build's app.py
    lines = [l for l in first_model_lines(text) if l.startswith('HETATM')]
    info = {'records': [], 'raw_lines': []}
    for line in lines:
        if len(line) >= 30:
            info['records'].append({
                'atom_serial': line[6:11].strip(), 'atom_name': line[12:16].strip(),
                'residue_name': line[17:20].strip(), 'chain_id': line[21:22].strip(),
                'residue_number': line[22:26].strip(), 'x_coord': line[30:38].strip(),
                'y_coord': line[38:46].strip(), 'z_coord': line[46:54].strip(),
                'occupancy': line[54:60].strip() if len(line) > 54 else '',
                'temp_factor': line[60:66].strip() if len(line) > 60 else '',
                'element': line[76:78].strip() if len(line) > 76 else ''})
            info['raw_lines'].append(line)
    return info


def summarise(text):
    d = PDBAnalyzer().parse_pdb_content(text)
    seqs = SequenceAnalyzer().extract_sequences(d)
    geo = StructuralAnalyzer().analyze_geometry(d)
    ang = AngleAnalyzer().calculate_bond_angles(d)
    dist = DistanceAnalyzer().calculate_ca_distances(d)
    phys = SequenceAnalyzer().analyze_physicochemical([s['sequence'] for s in seqs])
    return {
        'header': {k: d.get(k) for k in ('structure_id', 'resolution', 'experimental_method', 'title', 'organism',
                                         'total_atoms', 'total_residues', 'total_chains', 'ca_atoms',
                                         'backbone_atoms', 'model_count')},
        'chains': d['chains'],
        'geometry': {k: geo[k] for k in ('radius_of_gyration', 'surface_area', 'surface_area_method',
                                         'geometric_centroid', 'atom_count')},
        'angles': [[a['chain_id'], a['residue_center'], a['residue_name'], a['complementary_angle']]
                   for a in ang['bond_angles']],
        'angle_statistics': {k: float(v) for k, v in ang['angle_statistics'].items()},
        'smallest_angles': [[a['chain_id'], a['residue_center'], a['complementary_angle']] for a in ang['smallest_angles']],
        'distances': [[x['chain_id'], x['from_residue'], x['to_residue'], x['distance_angstrom']]
                      for x in dist['all_distances']],
        'sequences': [[s['chain_id'], s['sequence']] for s in seqs],
        'physicochemical': {k: (float(v) if isinstance(v, (int, float)) else v) for k, v in phys['properties'].items()},
        'hetatm': check_hetatoms(text),
    }


ref = {}
for pid in IDS:
    text = gzip.decompress((DATA / f"{pid}.pdb.gz").read_bytes()).decode()
    ref[pid] = summarise(text)
    print(pid, len(ref[pid]['angles']), len(ref[pid]['distances']), len(ref[pid]['hetatm']['records']))
out = Path(__file__).parent / "reference" / "current_build.json.gz"
out.write_bytes(gzip.compress(json.dumps(ref, default=float).encode()))
print("written", out)
