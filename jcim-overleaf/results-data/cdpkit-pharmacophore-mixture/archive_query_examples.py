"""Archive the four existing geometry-selected queries for layout-only redraws."""
from pathlib import Path
import hashlib
import json
import numpy as np
from rdkit import Chem

HERE = Path(__file__).resolve().parent
provenance = json.loads((HERE / 'provenance.json').read_text())
source = Path(provenance['source_directory'])
for key in ['query_manifest', 'query_examples']:
    record = provenance['source_files'][key]
    assert hashlib.sha256(Path(record['path']).read_bytes()).hexdigest() == record['sha256']
families = ['individual_ligand', 'individual_interaction', 'shared_ligand', 'shared_protein']
candidates = {family: [] for family in families}
for path in sorted((source / 'queries').glob('*.jsonl')):
    for line in path.open():
        query = json.loads(line)
        if query['condition'] == '4/4' and float(query['radius_angstrom']) == .5:
            xyz = np.asarray([feature['xyz'] for feature in query['features']])
            extent = float(np.linalg.norm(xyz[:, None, :] - xyz[None, :, :], axis=2).max())
            candidates[query['family']].append((extent, query['query_id'], query, path))
examples = []
for family in families:
    rows = sorted(candidates[family], key=lambda row: row[:2])
    _, _, query, query_path = rows[len(rows) // 2]
    ligand = source / 'native_inputs' / query['alignment_reference_id'] / 'ligand.sdf'
    molecule = next(m for m in Chem.SDMolSupplier(str(ligand), removeHs=False) if m is not None)
    heavy = [list(molecule.GetConformer().GetAtomPosition(a.GetIdx()))
             for a in molecule.GetAtoms() if a.GetAtomicNum() > 1]
    examples.append({'family': family, 'query': query, 'heavy_atom_coordinates': heavy,
                     'sources': {str(path): hashlib.sha256(path.read_bytes()).hexdigest()
                                 for path in [query_path, ligand]}})
(HERE / 'query-example-geometries.json').write_text(json.dumps({
    'selection': 'Original renderer: median maximum feature-pair distance among 4/4, 0.5 Å queries; ties ordered by query_id.',
    'source_figure_sha256': provenance['source_files']['query_examples']['sha256'],
    'examples': examples,
}, indent=2) + '\n')
print('Archived the four original query examples and their heavy-atom coordinates.')
