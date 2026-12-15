"""Plot each method's geometric diversity against its median energy dispersion."""
import hashlib
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import NullLocator
import pandas as pd

HERE = Path(__file__).resolve().parent
PAPER = HERE.parents[1]
palette = json.loads((PAPER / 'sampling-data/palette.json').read_text())
styles = {name: (color, marker) for name, color, marker in palette.values()}
core = pd.read_csv(PAPER / 'energy-data/summary.csv')
ref = pd.read_csv(PAPER / 'results-data/core-ref-protocol/ref/summary.csv')
plinder = pd.read_csv(HERE / 'summary.csv')
plt.rcParams.update({
    'font.family': 'DejaVu Sans', 'font.size': 9, 'axes.titlesize': 10,
    'axes.labelsize': 9, 'xtick.labelsize': 8, 'ytick.labelsize': 8,
    'axes.edgecolor': '#95A3AE', 'axes.labelcolor': '#203747', 'text.color': '#203747',
    'xtick.color': '#485E6C', 'ytick.color': '#485E6C', 'axes.linewidth': .65,
    'axes.spines.top': False, 'axes.spines.right': False, 'pdf.fonttype': 42,
    'svg.fonttype': 'none', 'savefig.facecolor': 'white', 'figure.facecolor': 'white',
})

# Offsets affect only the text. Open symbols preserve near-coincident points.
labels = {
    'Torsion raw': ('Torsion raw', [(-9, 0), (-10, 0), (-10, 0)]),
    'Torsional Diffusion': ('Torsional Diffusion', [(-9, 8), (-9, 5), (9, 9)]),
    'Qwen 1.7B FSQ': ('Qwen', [(9, -3), (-9, 3), (-9, 3)]),
    'FlowR': ('FlowR', [(-9, 0), (-9, -5), (9, 0)]),
    'RDKit raw': ('RDKit raw', [(9, 6), (-9, 12), (-8, 12)]),
    'LoQI': ('LoQI', [(-9, 12), (-7, 10), (0, 12)]),
}
key = ['RDKit minimized', 'Torsion minimized', 'MCF drugs-L', 'NExT-Mol DMT-L', 'ChEMBL3D-PB']


def symbol(name):
    color, marker = styles[name]
    if name == 'ChEMBL3D-PB':
        return dict(marker=marker, ms=12, mec=color, mfc='none', mew=.9)
    if name == 'Torsion minimized':
        return dict(marker=marker, ms=7, mec=color, mfc='none', mew=1.15)
    if name == 'MCF drugs-L':
        return dict(marker=marker, ms=10, mec=color, mfc='none', mew=1.05)
    size = {'RDKit minimized': 3.6, 'LoQI': 6.5}.get(name, 6.3)
    return dict(marker=marker, ms=size, mec='white', mfc=color, mew=.5)


fig, axes = plt.subplots(1, 3, figsize=(9, 3.0))
fig.subplots_adjust(left=.092, right=.982, top=.875, bottom=.28, wspace=.21)
points = []
for i, (cohort, data, title) in enumerate([
    ('plinder', plinder, 'A   PLINDER (log scale)'),
    ('core', core, 'B   CASF core'),
    ('ref', ref, 'C   PDBbind ref'),
]):
    ax = axes[i]
    ax.set_title(title, loc='left', weight='bold', pad=7)
    ax.set_axisbelow(True)
    ax.grid(color='#DBE4EA', lw=.55)
    ax.tick_params(length=2.5, width=.6)
    ax.set_xlabel('Mean clusters at 0.5 Å', labelpad=5)
    if cohort == 'plinder':
        ax.set_ylabel('Median energy SD (kcal/mol)', labelpad=5)
        ax.set_yscale('log')
        ax.set_ylim(2.2, 8000)
        ax.set_yticks([3, 10, 30, 100, 300, 1000, 3000], ['3', '10', '30', '100', '300', '1,000', '3,000'])
        ax.yaxis.set_minor_locator(NullLocator())
        ax.set_xlim(25, 440)
        ax.set_xticks([100, 200, 300, 400])
    else:
        ax.set_xlim(17, 59)
        ax.set_xticks([20, 30, 40, 50])
        ax.set_ylim(0, 45)
        ax.set_yticks([0, 10, 20, 30, 40])
    rows = data.set_index('label')
    for name in core.label:
        if name not in rows.index:
            continue
        row = rows.loc[name]
        x, y = row.mean_clusters_0p5, row.median_energy_std
        # RDKit minimized and LoQI have nearly identical coordinates on ref.
        ax.plot(x, y, ls='none', zorder=4 if name == 'RDKit minimized' else 3, **symbol(name))
        if name in labels:
            label, offsets = labels[name]
            dx, dy = offsets[i]
            ax.annotate(label, (x, y), xytext=(dx, dy), textcoords='offset points',
                        ha='center' if dx == 0 else ('left' if dx > 0 else 'right'),
                        va='center', fontsize=8.8,
                        arrowprops=dict(arrowstyle='-', lw=.65, color=styles[name][0],
                                        shrinkA=1, shrinkB=3.5))
    for metric in ['mean_clusters_0p5', 'median_energy_std']:
        for name in core.label:
            if name in rows.index:
                points.append(dict(cohort=cohort, method=name, metric=metric,
                                   value=rows.at[name, metric], n_molecules=rows.at[name, 'n_molecules']))

handles = [Line2D([], [], ls='none', label=name, **symbol(name)) for name in key]
fig.legend(handles=handles, ncol=len(key), loc='lower center', bbox_to_anchor=(.527, .005),
           frameon=False, fontsize=8.8, handlelength=1.2, handletextpad=.45, columnspacing=1.6)

outputs = []
for ext in ['pdf', 'png', 'svg']:
    path = PAPER / 'figures' / f'figure-energy-dispersion.{ext}'
    fig.savefig(path, dpi=260)
    outputs.append(path)
plt.close(fig)
svg = outputs[-1]
svg.write_text('\n'.join(line.rstrip() for line in svg.read_text().splitlines()) + '\n')
pd.DataFrame(points).to_csv(HERE / 'figure-points.csv', index=False)
sources = [HERE / 'summary.csv', HERE / 'per-molecule.csv', HERE / 'protocol-audit.json',
           PAPER / 'energy-data/summary.csv', PAPER / 'results-data/core-ref-protocol/ref/summary.csv',
           PAPER / 'sampling-data/palette.json', Path(__file__).resolve()]
(HERE / 'rendered-files.json').write_text(json.dumps({
    'inputs': {str(p.relative_to(PAPER)): hashlib.sha256(p.read_bytes()).hexdigest() for p in sources},
    'outputs': {str(p.relative_to(PAPER)): hashlib.sha256(p.read_bytes()).hexdigest() for p in outputs},
}, indent=2) + '\n')
print('Rendered Figure 2 from the PLINDER, CASF core and PDBbind ref summaries.')
