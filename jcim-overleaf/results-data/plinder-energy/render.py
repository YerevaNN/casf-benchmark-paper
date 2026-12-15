"""Render PLINDER Figure 2 and the stacked core/ref energy distributions."""
import hashlib
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FixedLocator, NullFormatter
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
PAPER = HERE.parents[1]
CORE = PAPER / 'energy-data'
REF = PAPER / 'results-data/core-ref-protocol/ref'
palette = json.loads((PAPER / 'sampling-data/palette.json').read_text())
colors = {name: color for name, color, _ in palette.values()}
ink, sub, grid = '#142e43', '#435e71', '#dce5ec'
plt.rcParams.update({
    'font.family': 'DejaVu Sans', 'font.size': 10, 'text.color': ink, 'axes.labelcolor': ink,
    'axes.edgecolor': '#94a8b6', 'axes.linewidth': .68, 'xtick.color': sub,
    'axes.spines.top': False, 'axes.spines.left': False, 'axes.spines.right': False,
    'xtick.major.size': 3, 'xtick.major.width': .6, 'axes.axisbelow': True, 'pdf.fonttype': 42,
    'svg.fonttype': 'none', 'figure.facecolor': 'white', 'axes.facecolor': 'white',
    'svg.hashsalt': 'energy-dispersion',
})

# Layout in points, with room for the method names and both numerical columns.
WIDTH, LEFT, RIGHT = 655, 174, 583
PANEL_HEIGHT = 282
outputs = []


def ligand_offsets(x, median, limits):
    """Spread nearby PLINDER dots vertically, reserving space for the median."""
    dx = (RIGHT - LEFT) * np.log10(x / median) / np.log10(limits[1] / limits[0])
    dy = np.zeros(len(x))
    order = np.argsort(np.abs(dx))
    steps = np.arange(.16, 8.65, .16)
    candidates = np.r_[0, np.column_stack([steps, -steps]).ravel()]
    for k, j in enumerate(order):
        previous = order[:k]
        available = candidates[np.abs(candidates) + abs(dx[j]) >= 5.2]
        if k:
            distance = np.hypot(available[:, None] - dy[previous], dx[j] - dx[previous])
            dy[j] = available[np.argmax(np.minimum(distance.min(axis=1), 3.62))]
        else:
            dy[j] = available[0]
    return dy


def panel(fig, top, title, summary, rows, cohort):
    plinder = cohort == 'plinder'
    height = fig.get_figheight() * 72
    base = top - 212
    row_height = (top - base) / len(summary)

    def text(x, y, label, align='left', size=10, bold=False):
        fig.text(x / WIDTH, y / height, label, ha=align, va='center', size=size,
                 weight='bold' if bold else 'normal', color=ink, linespacing=1.12)

    def rule(y, start, end, color):
        fig.add_artist(Line2D([start / WIDTH, end / WIDTH], [y / height] * 2,
                              lw=.6, color=color, transform=fig.transFigure))

    ax = fig.add_axes([LEFT / WIDTH, base / height, (RIGHT - LEFT) / WIDTH, (top - base) / height])
    if plinder:
        ax.set_xscale('log')
        ax.set_xlim(.205, 151000)
        ticks = [.3, 1, 10, 100, 1000, 10000, 100000]
        ax.set_xticks(ticks, ['0.3'] + [f'{x:,}' for x in ticks[1:]])
        ax.set_xlabel('Within-ligand SD of MMFF94s energy (kcal/mol, log scale)', fontsize=10.1, labelpad=6)
    else:
        # Give zero to one the same width as one logarithmic decade.
        ax.set_xscale('symlog', linthresh=1, linscale=.9, base=10)
        ax.set_xlim(-.13, 4500000)
        ticks = [0, 1, 10, 100, 1000, 10000, 100000, 1000000]
        ax.set_xticks(ticks, [f'{x:,}' for x in ticks])
        ax.set_xlabel('Within-entry SD of MMFF94s energy (kcal/mol, log scale above 1)', fontsize=10.1, labelpad=6)
    ax.set_ylim(len(summary) - .5, -.5)
    ax.tick_params(axis='x', labelsize=9.05, pad=4)
    ax.xaxis.set_minor_locator(FixedLocator([3 * tick for tick in ticks if 1 <= tick < ax.get_xlim()[1] / 3]))
    ax.xaxis.set_minor_formatter(NullFormatter())
    ax.tick_params(axis='x', which='minor', length=2, width=.55, color=grid)
    ax.set_yticks([])
    ax.grid(axis='x', linewidth=.58, color=grid)
    ax.grid(axis='x', which='minor', linewidth=.47, color='#edf1f5')
    ax.hlines(range(len(summary)), *ax.get_xlim(), color='#eaf0f3', linewidth=.55, zorder=0)

    head = top + 16
    text(5, head, title, size=10.7 if plinder else 10.25, bold=True)
    text(135 if plinder else 140, head, 'Mean clusters\nat 0.5 Å', 'center', 9.25, True)
    text(WIDTH - 5, head, 'Median SD\n(kcal/mol)', 'right', 9.25, True)
    rule(top + 1, 4, WIDTH - 4, '#8299ac')
    rule(base, 4, LEFT - 10, '#a0b2bf')
    rule(base, RIGHT + 9, WIDTH - 4, '#a0b2bf')
    handles = [
        Line2D([], [], ls='', marker='o', ms=4.4, color='#839aaa',
               label='One ligand' if plinder else 'One entry'),
        Line2D([], [], ls='', marker='D', ms=4.6, color=ink,
               label='Median across ligands' if plinder else 'Median across entries'),
    ]
    fig.legend(handles=handles, loc='center', bbox_to_anchor=((LEFT + RIGHT) / 2 / WIDTH, head / height),
               ncol=2, frameon=False, fontsize=9.6, handletextpad=.22, handlelength=1.2, columnspacing=1.8)

    ordered = summary.sort_values('mean_clusters_0p5')
    if not plinder:
        baseline = ordered.label.eq('ChEMBL3D-PB')
        ordered = pd.concat([ordered[~baseline], ordered[baseline]])
        rule(base + row_height, 4, WIDTH - 4, '#b9cad4')
    rng = np.random.default_rng(98)
    for i, r in enumerate(ordered.itertuples()):
        group = rows[rows.method.eq(r.method)].dropna(subset=['std_energy'])
        x = np.sort(group.std_energy.to_numpy())
        mean, median = group.clusters_0p5.mean(), np.median(x)
        assert len(x) == r.n_molecules == group.clusters_0p5.count()
        assert np.isfinite(x).all() and x.min() >= 0 and x.max() < ax.get_xlim()[1]
        np.testing.assert_allclose([mean, median], [r.mean_clusters_0p5, r.median_energy_std], rtol=1e-12)
        y = top - (i + .5) * row_height
        color = colors[r.label]
        text(5, y, r.label, size=10.15)
        text(159, y, f'{mean:.1f}', 'right')
        text(WIDTH - 5, y, f'{median:,.1f}', 'right', 10.1, True)
        if plinder:
            visible = x[x >= ax.get_xlim()[0]]
            offsets = ligand_offsets(visible, median, ax.get_xlim()) / row_height
            ax.scatter(visible, offsets + i, s=11.8, c=color, alpha=.65, lw=0, zorder=3)
            if len(visible) != len(x):
                assert len(x) - len(visible) == 1 and x[0] < .001
                ax.scatter([.22], [i], marker='<', s=19, color=color, lw=0, clip_on=False, zorder=3)
                ax.text(.267, i, '<0.001', size=8.1, va='center', color=ink)
        else:
            # Only vertical jitter. All finite values, including exact zeros, keep their x coordinates.
            offsets = rng.uniform(-.33, .33, len(x))
            dense = cohort == 'ref'
            ax.scatter(x, i + offsets, s=3.7 if dense else 8, color=color, alpha=.48 if dense else .62,
                       lw=0, zorder=3, rasterized=dense)
        ax.scatter([median], [i], marker='D', s=31.5, color=ink, edgecolors='white', linewidth=.65, zorder=4)


def save(fig, name):
    for ext in ['pdf', 'png', 'svg']:
        path = PAPER / 'figures' / f'{name}.{ext}'
        metadata = {'pdf': {'CreationDate': None}, 'svg': {'Date': None}, 'png': {}}
        fig.savefig(path, dpi=300, metadata=metadata[ext])
        if ext == 'svg':
            path.write_text('\n'.join(line.rstrip() for line in path.read_text().splitlines()) + '\n')
        outputs.append(path)
    plt.close(fig)


plinder = pd.read_csv(HERE / 'summary.csv')
core = pd.read_csv(CORE / 'summary.csv')
ref = pd.read_csv(REF / 'summary.csv')
ligands = pd.read_csv(HERE / 'per-molecule.csv').rename(columns={
    'label': 'method', 'energy_std': 'std_energy', 'greedy_clusters_0p5': 'clusters_0p5',
})
main = plt.figure(figsize=(WIDTH / 72, PANEL_HEIGHT / 72))
panel(main, PANEL_HEIGHT - 31, 'PLINDER', plinder, ligands, 'plinder')
save(main, 'figure-energy-dispersion')

height = 2 * PANEL_HEIGHT + 14
supporting = plt.figure(figsize=(WIDTH / 72, height / 72))
panel(supporting, height - 31, 'A   CASF core', core, pd.read_csv(CORE / 'per_molecule.csv'), 'core')
panel(supporting, PANEL_HEIGHT - 31, 'B   PDBbind ref', ref, pd.read_csv(REF / 'per_molecule.csv'), 'ref')
save(supporting, 'supporting/core-ref-energy-dispersion')

# Keep the archived summary export in its original order for comparisons across figure revisions.
points = []
for cohort, data in [('plinder', plinder), ('core', core), ('ref', ref)]:
    rows = data.set_index('label')
    for metric in ['mean_clusters_0p5', 'median_energy_std']:
        for name in core.label:
            if name in rows.index:
                points.append(dict(cohort=cohort, method=name, metric=metric,
                                   value=rows.at[name, metric], n_molecules=rows.at[name, 'n_molecules']))
pd.DataFrame(points).to_csv(HERE / 'figure-points.csv', index=False)
sources = [HERE / 'summary.csv', HERE / 'per-molecule.csv', HERE / 'protocol-audit.json',
           CORE / 'summary.csv', CORE / 'per_molecule.csv', REF / 'summary.csv', REF / 'per_molecule.csv',
           PAPER / 'sampling-data/palette.json', Path(__file__).resolve()]
(HERE / 'rendered-files.json').write_text(json.dumps({
    'inputs': {str(p.relative_to(PAPER)): hashlib.sha256(p.read_bytes()).hexdigest() for p in sources},
    'outputs': {str(p.relative_to(PAPER)): hashlib.sha256(p.read_bytes()).hexdigest() for p in outputs},
}, indent=2) + '\n')
print('Rendered PLINDER Figure 2 and the stacked CASF core and PDBbind ref distributions.')
