"""Render Figure 3 and the supporting PLINDER MAT-R curve from saved expectations."""
import hashlib
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import NullLocator
import pandas as pd

HERE = Path(__file__).resolve().parent
PAPER = HERE.parents[1]
core = PAPER / 'sampling-data'
ref = PAPER / 'results-data/core-ref-protocol/ref'
display = json.loads((core / 'display.json').read_text())
palette = json.loads((core / 'palette.json').read_text())
plinder = pd.read_csv(HERE / 'plinder-curves.csv')
pl_methods = ['qwen_1p7b_v2_coordtoken_step41054', 'loqi_druglike', 'flowr_druglike', 'nextmol_dmt_l_druglike']
names = ['Qwen', 'LoQI', 'FlowR', 'NExT-Mol']
line_styles = ['-', '-', (0, (3, 2)), (0, (4, 1.4, 1, 1.4))]
methods = display['methods']
assert [palette[m.removesuffix('_fixed')][0].split()[0] for m in methods] == names
assert display['hit_threshold'] == .75
plt.rcParams.update({
    'font.family': 'DejaVu Sans', 'font.size': 9.4, 'axes.titlesize': 10.1,
    'axes.labelsize': 9.3, 'xtick.labelsize': 8.5, 'ytick.labelsize': 8.5,
    'axes.edgecolor': '#95A3AE', 'axes.labelcolor': '#203747', 'text.color': '#203747',
    'xtick.color': '#485E6C', 'ytick.color': '#485E6C', 'axes.linewidth': .65,
    'axes.spines.top': False, 'axes.spines.right': False, 'pdf.fonttype': 42,
    'svg.fonttype': 'none', 'savefig.facecolor': 'white', 'figure.facecolor': 'white',
})


def curves(ax, data, metric):
    ax.set_xscale('log')
    ax.set_xlim(9, 1140)
    ax.set_xticks([10, 30, 100, 300, 1000], ['10', '30', '100', '300', '1,000'])
    ax.xaxis.set_minor_locator(NullLocator())
    ax.set_axisbelow(True)
    ax.grid(color='#DBE4EA', lw=.55)
    ax.tick_params(length=2.5, width=.6, pad=3.5)
    ax.set_xlabel('Candidate budget' if metric == 'recovery' else 'Supplied conformers sampled', labelpad=5)
    if metric == 'mat_r':
        ax.set_ylim(.3, 1)
        ax.set_ylabel('Expected MAT-R (Å)')
    else:
        ax.set_ylim(40, 96)
        ax.set_yticks([40, 50, 60, 70, 80, 90])
        ax.set_ylabel('Expected recovery (%)' if metric == 'recovery' else 'Expected COV-R (%)')
    keys = methods if metric == 'recovery' else pl_methods
    for i, key in enumerate(keys):
        _, color, marker = palette[methods[i].removesuffix('_fixed')]
        rows = data.loc[data.method.eq(key)].sort_values('budget')
        marks = rows.budget.isin([10, 100, 1000])
        assert len(rows) == 63 and marks.sum() == 3
        values = rows[metric] if metric == 'mat_r' else 100 * rows[metric]
        ax.plot(rows.budget, values, label=names[i], color=color, ls=line_styles[i],
                lw=1.8 if i < 2 else 1.35, marker=marker, ms=4.6, mew=.35, mec='white',
                markevery=marks.to_numpy(), zorder=6-i)


outputs = []


def save(fig, name):
    for ext in ['pdf', 'png', 'svg']:
        path = PAPER / 'figures' / f'{name}.{ext}'
        fig.savefig(path, dpi=260)
        if ext == 'svg':
            path.write_text('\n'.join(line.rstrip() for line in path.read_text().splitlines()) + '\n')
        outputs.append(path)
    plt.close(fig)


plt.rcParams.update({'axes.titlesize': 11, 'axes.labelsize': 9.8,
                     'xtick.labelsize': 9.3, 'ytick.labelsize': 9.3,
                     'axes.labelcolor': '#142E43', 'text.color': '#142E43'})
fig, axes = plt.subplots(1, 3, figsize=(9, 2.95))
fig.subplots_adjust(left=.072, right=.979, top=.74, bottom=.23, wspace=.33)
for ax, title in zip(axes, ['A   PLINDER-MultiRef', 'B   CASF core', 'C   PDBbind ref']):
    ax.set_title(title, loc='left', weight='bold', pad=7)
curves(axes[0], plinder, 'coverage')
for ax, source in zip(axes[1:], [core, ref]):
    data = pd.read_csv(source / 'recovery_curves.csv')
    curves(ax, data[data.threshold.eq(display['hit_threshold'])], 'recovery')
    reference = json.loads((source / 'reference.json').read_text())['hit_rates']['0.75']
    ax.axhline(100 * reference, color=palette['chembl3d_gt_pb'][1], lw=1.15, ls=(0, (5, 3)), label='Stored ChEMBL3D-PB')
handles, labels = axes[1].get_legend_handles_labels()
fig.legend(handles, labels, loc='upper center', ncol=5, frameon=False, fontsize=10.1,
           handlelength=2.35, handletextpad=.55, columnspacing=1.8)
save(fig, display['figure_name'])

fig, ax = plt.subplots(figsize=(5.5, 2.75))
fig.subplots_adjust(left=.125, right=.962, top=.825, bottom=.217)
curves(ax, plinder, 'mat_r')
fig.legend(loc='upper center', ncol=4, frameon=False, fontsize=9.4, handletextpad=.5, columnspacing=1.55)
save(fig, 'supporting/plinder-mat-r-budget')

inputs = [HERE / 'plinder-curves.csv', HERE / 'plinder-per-molecule-curves.csv',
          core / 'recovery_curves.csv', ref / 'recovery_curves.csv',
          core / 'reference.json', ref / 'reference.json', core / 'palette.json',
          core / 'display.json', Path(__file__).resolve()]
(HERE / 'rendered-files.json').write_text(json.dumps({
    'inputs': {str(p.relative_to(PAPER)): hashlib.sha256(p.read_bytes()).hexdigest() for p in inputs},
    'outputs': {str(p.relative_to(PAPER)): hashlib.sha256(p.read_bytes()).hexdigest() for p in outputs},
}, indent=2) + '\n')
print('Rendered Figure 3 and supporting PLINDER MAT-R curves.')
