"""Export the companion energy table from the archived common-protocol summaries."""
import csv
from pathlib import Path

HERE = Path(__file__).resolve().parent
RESULTS = HERE.parent
PANELS = [
    ('PLINDER', 22, RESULTS / 'plinder-energy/summary.csv'),
    ('CASF core', 94, RESULTS.parent / 'energy-data/summary.csv'),
    ('PDBbind ref', 1044, HERE / 'ref/summary.csv'),
]

rows = []
for panel, size, source in PANELS:
    with source.open() as stream:
        for row in csv.DictReader(stream):
            # Keep the original decimal strings, including extreme finite values.
            assert int(row['n_molecules']) <= size
            finite, failed = int(row['n_conformers']), int(row['n_failed'])
            rows.append({
                'panel': panel, 'method': row['label'], 'method_id': row['method'],
                'entries': size, 'defined_energy_sd': row['n_molecules'],
                'passing_conformers': finite + failed, 'finite_energies': finite,
                'undefined_energies': failed,
                'median_energy_sd_kcal_mol': row['median_energy_std'],
                'mean_energy_sd_kcal_mol': row['mean_energy_std'],
                'median_mean_energy_kcal_mol': row.get('median_mean_energy', ''),
                'median_paired_difference_vs_chembl3d_pb_kcal_mol': row.get('median_mean_energy_delta_chembl', ''),
            })

with (RESULTS / 'energy-summary.csv').open('w', newline='') as stream:
    writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator='\n')
    writer.writeheader()
    writer.writerows(rows)
