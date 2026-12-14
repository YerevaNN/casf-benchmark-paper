"""Verify the paper's PLINDER scores and count undefined cached distances."""
import csv
import hashlib
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
PAPER = HERE.parents[1]


def check(directory):
    hashes = json.loads((HERE / 'matrices.json').read_text())
    matrices = {}
    for name, digest in hashes.items():
        path = directory / name
        if hashlib.sha256(path.read_bytes()).hexdigest() != digest:
            raise ValueError(path)
        # The checked archive stores its SMILES list as a NumPy object array.
        with np.load(path, allow_pickle=True) as data:
            for i, smiles in enumerate(data['smiles']):
                matrices[path.stem, smiles] = data[f'm{i}'].astype(float)

    panels = [('primary', PAPER / 'plinder22-data/per-molecule.csv'),
              ('qwen', PAPER / 'results-data/qwen-size-representation/plinder-per-molecule.csv')]
    checked = set()
    for panel, table in panels:
        with table.open() as f:
            rows = list(csv.DictReader(f))
        for row in rows:
            key = row['label'], row['smiles']
            matrix = matrices[key]
            assert matrix.shape == (int(row['num_true_confs']), int(row['num_gen_confs']))
            finite = np.isfinite(matrix)
            distances = np.where(finite, matrix, np.inf)
            for metric, axis in [('r', 1), ('p', 0)]:
                nearest = distances.min(axis=axis)
                assert np.isfinite(nearest).all()
                assert abs(nearest.mean() - float(row[f'mat_{metric}'])) < 1e-12
                for cutoff in (0.5, 0.75, 1.0):
                    tag = str(cutoff).replace('.', 'p')
                    assert abs((nearest <= cutoff).mean() - float(row[f'cov_{metric}_{tag}'])) < 1e-12
            if key not in checked:
                checked.add(key)
                yield [panel, row['label'], row['name'], *matrix.shape, matrix.size,
                       int((~finite).sum())]
    assert len(checked) == len(matrices) == 286


if __name__ == '__main__':
    writer = csv.writer(sys.stdout, lineterminator='\n')
    writer.writerow(['cohort', 'method', 'molecule', 'references', 'generated', 'pairs', 'undefined'])
    writer.writerows(check(Path(sys.argv[1])))
