"""Render the paired targets and secondary core/ref measures in Table 1 order."""
import csv
from pathlib import Path

HERE = Path(__file__).resolve().parent
TABLES = HERE.parents[1] / 'tables'
STORED = 'ChEMBL3D-PB'
METHODS = [
    'RDKit raw', 'RDKit minimized', 'Torsion raw', 'Torsion minimized',
    'Torsional Diffusion', 'MCF drugs-L', 'NExT-Mol DMT-L', 'FlowR',
    'Qwen 1.7B FSQ', 'LoQI', STORED,
]


def read(number):
    data = {}
    with (HERE / f'table{number}.csv').open() as stream:
        for row in csv.DictReader(stream):
            if row['cohort'] == 'plinder':
                continue
            key = (row['method'], row['cohort'], row.get('budget', 'chembl_count'))
            assert key not in data
            data[key] = row
    return data


def write(name, caption, columns, head, body, notes):
    tex = [r'% Rebuild with results-data/three-dataset-tables/build_tables.py.',
           r'\begin{table*}[!htbp]', r'\centering\footnotesize',
           r'\setlength{\tabcolsep}{2pt}', r'\renewcommand{\arraystretch}{1.12}',
           r'\caption{' + caption + '}', r'\label{tab:' + name + '}',
           r'\par\smallskip', r'\begin{tabular*}{\linewidth}{' + columns + '}',
           r'\toprule', *head, r'\midrule', *body, r'\bottomrule', r'\end{tabular*}',
           r'\par\smallskip', r'\begin{minipage}{\linewidth}', notes,
           r'\end{minipage}', r'\end{table*}']
    (TABLES / f'{name}.tex').write_text('\n'.join(tex) + '\n')


diversity, recovery, targets = [read(i) for i in (1, 2, 3)]
assert len(diversity) == len(recovery) == 22 and len(targets) == 42
paired, secondary = [], []
for i, method in enumerate(METHODS):
    baseline = method == STORED
    if baseline:
        paired.append(r'\hdashline')
        secondary.append(r'\hdashline')
    elif i % 2 == 0:
        secondary.append(r'\rowcolor{tableShade}')

    extra = [method]
    for budget in (['chembl_count'] if baseline else ['chembl_count', 'fixed']):
        if not baseline and i % 2 == 0:
            paired.append(r'\rowcolor{tableShade}')
        target = 'Stored' if baseline else 'ChEMBL' if budget == 'chembl_count' else '1,000'
        cells = [method if budget == 'chembl_count' else '', target]
        for cohort in ('core', 'ref'):
            key = (method, cohort, budget)
            row = targets[key]
            cells.extend([f"{float(row['mean_retained']):,.1f}", f"{float(row['distance']):.3f}",
                          f"{float(row['clusters']):.1f}"])
            if budget == 'chembl_count':
                extra.extend([f"{float(diversity[key]['clusters_1p0']):.1f}",
                              f"{float(diversity[key]['largest_percent']):.1f}",
                              f"{float(recovery[key]['recovery_0p5']):.1f}"])
        paired.append(' & '.join(cells) + r' \\')
    secondary.append(' & '.join(extra) + r' \\')

write('two-targets', 'Retained ensemble size, reference matching and geometric diversity at two candidate targets.',
      r'@{\extracolsep{\fill}}llrrr@{\hspace{8pt}}rrr@{}', [
          r' & & \multicolumn{3}{c}{\textbf{CASF core (94)}} & \multicolumn{3}{c}{\textbf{PDBbind ref (1,044)}} \\',
          r'\cmidrule(lr){3-5}\cmidrule(l){6-8}',
          r'Method & Target & Retained & Best RMSD & Clusters & Retained & Best RMSD & Clusters \\',
      ], paired, r"""Targets count candidates before PoseBusters filtering. ChEMBL denotes the
ligand-specific ChEMBL3D count. Retained counts average passing conformers
over all entries, including zeros. Mean Best RMSD (\AA{}) and mean cluster
counts at 0.5~\AA{} use entries with defined measurements. The filtered
stored ensemble (ChEMBL3D-PB) is the same at both targets.""")

write('core-ref-secondary', r'Geometric diversity and recovery at the ChEMBL count on core and ref.',
      r'@{\extracolsep{\fill}}lrrr@{\hspace{8pt}}rrr@{}', [
          r' & \multicolumn{3}{c}{\textbf{CASF core (94)}} & \multicolumn{3}{c}{\textbf{PDBbind ref (1,044)}} \\',
          r'\cmidrule(lr){2-4}\cmidrule(l){5-7}',
          r'Method & Clusters & Largest (\%) & Hit@0.5 (\%) & Clusters & Largest (\%) & Hit@0.5 (\%) \\',
      ], secondary, r"""Clusters and Largest give the mean cluster count and mean percentage of
conformers in the largest cluster at 1.0~\AA{} across nonempty ensembles.
Hit@0.5 is the percentage of all entries with a PoseBusters-passing conformer
within 0.5~\AA{} of the reference. Empty ensembles count as misses.""")
