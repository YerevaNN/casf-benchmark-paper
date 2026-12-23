"""Render PLINDER Figure 2 and the core/ref energy quartiles in Figure S1."""
import hashlib
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import to_rgb
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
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


def plinder_panel(fig, top, summary, rows):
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
    ax.set_xscale('log')
    ax.set_xlim(.205, 151000)
    ticks = [.3, 1, 10, 100, 1000, 10000, 100000]
    ax.set_xticks(ticks, ['0.3'] + [f'{x:,}' for x in ticks[1:]])
    ax.set_xlabel('Within-ligand SD of MMFF94s energy (kcal/mol, log scale)', fontsize=10.1, labelpad=6)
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
    text(5, head, 'PLINDER-MultiRef', size=9.25, bold=True)
    text(142, head, 'Mean clusters\nat 0.5 Å', 'center', 9.25, True)
    text(WIDTH - 5, head, 'Median SD\n(kcal/mol)', 'right', 9.25, True)
    rule(top + 1, 4, WIDTH - 4, '#8299ac')
    rule(base, 4, LEFT - 10, '#a0b2bf')
    rule(base, RIGHT + 9, WIDTH - 4, '#a0b2bf')
    handles = [
        Line2D([], [], ls='', marker='o', ms=4.4, color='#839aaa',
               label='One ligand'),
        Line2D([], [], ls='', marker='D', ms=4.6, color=ink,
               label='Median across ligands'),
    ]
    fig.legend(handles=handles, loc='center', bbox_to_anchor=((LEFT + RIGHT) / 2 / WIDTH, head / height),
               ncol=2, frameon=False, fontsize=9.6, handletextpad=.22, handlelength=1.2, columnspacing=1.8)

    ordered = summary.sort_values('mean_clusters_0p5')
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
        visible = x[x >= ax.get_xlim()[0]]
        offsets = ligand_offsets(visible, median, ax.get_xlim()) / row_height
        ax.scatter(visible, offsets + i, s=11.8, c=color, alpha=.65, lw=0, zorder=3)
        if len(visible) != len(x):
            assert len(x) - len(visible) == 1 and x[0] < .001
            ax.scatter([.22], [i], marker='<', s=19, color=color, lw=0, clip_on=False, zorder=3)
            ax.text(.267, i, '<0.001', size=8.1, va='center', color=ink)
        ax.scatter([median], [i], marker='D', s=31.5, color=ink, edgecolors='white', linewidth=.65, zorder=4)


def energy_quartiles(directory):
    """Use all defined entry SDs, including zeros, before plotting on a log axis."""
    summary = pd.read_csv(directory / 'summary.csv')
    entries = pd.read_csv(directory / 'per_molecule.csv').dropna(subset=['std_energy'])
    grouped = entries.groupby('method')
    np.testing.assert_array_equal(grouped.size().loc[summary.method], summary.n_molecules)
    bounds = grouped.std_energy.quantile([.25, .75], interpolation='linear').unstack()
    bounds.columns = ['q25_energy_std', 'q75_energy_std']
    return summary.join(bounds, on='method', validate='one_to_one')


def supporting_figure(core, ref):
    """Align the two panels by method, with the stored ensemble below the generators."""
    counts = core.set_index('label').mean_clusters_0p5
    methods = counts.drop('ChEMBL3D-PB').sort_values().index.tolist() + ['ChEMBL3D-PB']
    width, top, row_height = 664, 50, 17.6
    bottom = top + len(methods) * row_height
    height = bottom + 52
    fig = plt.figure(figsize=(width / 72, height / 72))
    ax = fig.add_axes([0, 0, 1, 1], xlim=(0, width), ylim=(height, 0))
    ax.axis('off')
    muted, line, guide = '#466073', '#9AAFBF', '#DBE5EB'

    def text(x, y, label, size=9, align='left', color=ink, bold=False):
        ax.text(x, y, label, fontsize=size, ha=align, va='center', color=color,
                fontweight='bold' if bold else 'normal', zorder=5, linespacing=1.07)

    def rule(x, y, end_x, end_y, color=line, weight=.7, zorder=1):
        ax.plot([x, end_x], [y, end_y], color=color, lw=weight, zorder=zorder,
                solid_capstyle='butt')

    def interval(left, right, y, color, zorder=3):
        rgb = np.array(to_rgb(color))
        ax.add_patch(Rectangle((left, y - 3.6), right - left, 7.2, fc=.44 + .56 * rgb,
                               ec=.13 + .87 * rgb, lw=.57, zorder=zorder))

    text(5, top - 13, 'Method', 9.1, bold=True)
    rule(4, top, 660, top, ink, .8)
    panels = [(104, 'A    CASF core', core), (386, 'B    PDBbind ref', ref)]
    for origin, title, _ in panels:
        text(origin + 138, 11, title, 10.5, 'center', ink, True)
        rule(origin, 22, origin + 274, 22, line, .8)
        for offset, label in [(14, 'n'), (50, 'Mean\nclusters'), (151, 'Energy SD (kcal/mol)'),
                              (256, 'Median\nSD')]:
            text(origin + offset, top - 13, label, 8.25, 'center', muted, True)
    rule(4, bottom, 660, bottom, ink)
    rule(382, 4, 382, bottom, guide, .8)
    for i, method in enumerate(methods):
        y = top + (i + .5) * row_height
        text(5, y, method, 9.05)
        if method == 'ChEMBL3D-PB':
            rule(4, y - row_height / 2, 660, y - row_height / 2, line, .85)

    for origin, _, data in panels:
        left, right = origin + 77, origin + 226

        def scale(value):
            return left + np.log(value / .65) / np.log(140 / .65) * (right - left)

        for tick in [1, 3, 10, 30, 100]:
            x = scale(tick)
            rule(x, top + .4, x, bottom - .4, guide, .6)
            rule(x, bottom, x, bottom + 2.6)
            text(x, bottom + 10, str(tick), 8.1, 'center', muted)
        for i, row in enumerate(data.set_index('label').loc[methods].itertuples()):
            y = top + (i + .5) * row_height
            text(origin + 26, y, f'{row.n_molecules:,}', 8.4, 'right', muted)
            text(origin + 60.5, y, f'{row.mean_clusters_0p5:.1f}', 9, 'right')
            text(origin + 269, y, f'{row.median_energy_std:.1f}', 9.3, 'right', bold=True)
            assert .65 <= row.q25_energy_std <= row.median_energy_std <= row.q75_energy_std <= 140
            interval(scale(row.q25_energy_std), scale(row.q75_energy_std), y, colors[row.Index])
            x = scale(row.median_energy_std)
            rule(x, y - 5, x, y + 5, ink, 1.65, 4)

    mid = bottom + 33
    interval(51, 78, mid, '#607F95', 2)
    text(86, mid, 'Middle 50% of entries', 8.6)
    rule(203, mid - 5, 203, mid + 5, ink, 1.65)
    text(211, mid, 'Median', 8.6)
    text(615, mid, 'Clusters at 0.5 Å    ·    Energy SD on a logarithmic scale', 8.6, 'right', muted)
    return fig


def save(fig, name, dpi=300):
    for ext in ['pdf', 'png', 'svg']:
        path = PAPER / 'figures' / f'{name}.{ext}'
        metadata = {'pdf': {'CreationDate': None}, 'svg': {'Date': None}, 'png': {}}
        fig.savefig(path, dpi=dpi, metadata=metadata[ext])
        if ext == 'svg':
            path.write_text('\n'.join(line.rstrip() for line in path.read_text().splitlines()) + '\n')
        outputs.append(path)
    plt.close(fig)


plinder = pd.read_csv(HERE / 'summary.csv')
ligands = pd.read_csv(HERE / 'per-molecule.csv').rename(columns={
    'label': 'method', 'energy_std': 'std_energy', 'greedy_clusters_0p5': 'clusters_0p5',
})
main = plt.figure(figsize=(WIDTH / 72, PANEL_HEIGHT / 72))
plinder_panel(main, PANEL_HEIGHT - 31, plinder, ligands)
save(main, 'figure-energy-dispersion')

core = energy_quartiles(CORE)
ref = energy_quartiles(REF)
save(supporting_figure(core, ref), 'supporting/core-ref-energy-dispersion', dpi=250)

# Keep the archived summary export in its original order for comparisons across figure revisions.
points = []
for cohort, data in [('plinder', plinder), ('core', core), ('ref', ref)]:
    rows = data.set_index('label')
    metrics = ['mean_clusters_0p5', 'median_energy_std']
    if cohort != 'plinder':
        metrics.extend(['q25_energy_std', 'q75_energy_std'])
    for metric in metrics:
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
print('Rendered PLINDER Figure 2 and CASF core and PDBbind ref quartiles in Figure S1.')
