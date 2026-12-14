"""Render single-reference comparisons, PLINDER curves and the flexibility analysis."""

import json
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import NullLocator

HERE = Path(__file__).resolve().parent
DATA = HERE.parent
PAPER = DATA.parent
SAMPLING = PAPER / "sampling-data"
PALETTE = json.loads((SAMPLING / "palette.json").read_text())
METHODS = json.loads((SAMPLING / "display.json").read_text())["methods"]
LABELS = ["Qwen", "LoQI", "FlowR", "NExT-Mol"]
COLORS = [PALETTE[k.removesuffix("_fixed")][1] for k in METHODS]
INK = "#263746"
GRID = "#dce4e8"
plt.rcParams.update(
    {
        "pdf.fonttype": 42,
        "font.size": 9,
        "axes.titlesize": 10,
        "axes.titleweight": "bold",
        "axes.labelcolor": INK,
        "text.color": INK,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": "#94a3ae",
        "xtick.color": INK,
        "ytick.color": INK,
        "axes.axisbelow": True,
        "grid.color": GRID,
        "grid.linewidth": 0.6,
    }
)


def save(fig, name):
    fig.savefig(PAPER / "figures" / f"{name}.pdf", metadata={"CreationDate": None})
    plt.close(fig)


def breadth():
    d = pd.read_csv(DATA / "three-dataset-tables/table3.csv")
    ref = d.query("cohort == 'ref' and budget == 'fixed'").sort_values("clusters")
    assert len(ref) == 10 and (ref.n_total == 1044).all()
    colors = {name: color for name, color, _ in PALETTE.values()}
    fig, axes = plt.subplots(1, 2, figsize=(7.6, 3.14))
    fig.subplots_adjust(left=0.188, right=0.982, top=0.865, bottom=0.115, wspace=0.15)
    for ax, metric, title, xlim, ticks in [
        (axes[0], "clusters", "A   Mean clusters per ligand", (0, 352), [0, 100, 200, 300]),
        (axes[1], "recovery", "B   Recovery (%)", (70, 100), [70, 80, 90, 100]),
    ]:
        ax.set_title(title, loc="left", pad=8)
        ax.set(xlim=xlim, xticks=ticks, ylim=(-0.55, 9.55))
        ax.grid(axis="x")
        ax.spines["left"].set_visible(False)
        ax.tick_params(axis="y", length=0, pad=6)
        ax.set_yticks(range(10), ref.method if metric == "clusters" else [""] * 10)
        for j, (name, value) in enumerate(zip(ref.method, ref[metric])):
            if j % 2:
                ax.axhspan(j - 0.47, j + 0.47, color="#f4f7f9", zorder=-1)
            if metric == "clusters":
                ax.barh(j, value, height=0.44, color=colors[name])
            else:
                ax.plot(value, j, "o", ms=6.5, color=colors[name], mec="white", mew=0.45)
            ax.annotate(
                f"{value:.1f}",
                xy=(value, j),
                xytext=(6, 0),
                textcoords="offset points",
                va="center",
                fontsize=8.5,
            )
    save(fig, "breadth-recovery")


def log_scale(ax):
    ax.set_xscale("log")
    ax.set_xlim(10, 1000)
    ax.set_xticks([10, 30, 100, 300, 1000], ["10", "30", "100", "300", "1,000"])
    ax.xaxis.set_minor_locator(NullLocator())
    ax.grid()


# Locations for the method labels only. All points use the archived coordinates.
# The last field controls which edge of the label faces its marker.
LABEL_POSITIONS = {
    "core": {
        "Torsion raw": (51, 0.714, "right"),
        "Torsion minimized": (26, 0.676, "left"),
        "RDKit minimized": (24, 0.636, "left"),
        "RDKit raw": (36, 0.612, "left"),
        "FlowR": (52, 0.656, "right"),
        "Torsional Diffusion": (59, 0.570, "right"),
        "MCF drugs-L": (31, 0.586, "right"),
        "NExT-Mol DMT-L": (35, 0.501, "left"),
        "LoQI": (26, 0.507, "left"),
        "Qwen 1.7B FSQ": (56, 0.491, "right"),
        "ChEMBL3D-PB": (18, 0.469, "left"),
    },
    "ref": {
        "Torsion raw": (47, 0.727, "left"),
        "MCF drugs-L": (30, 0.692, "left"),
        "Torsion minimized": (17, 0.719, "left"),
        "NExT-Mol DMT-L": (31, 0.665, "left"),
        "FlowR": (47, 0.686, "left"),
        "RDKit minimized": (24.5, 0.602, "left"),
        "RDKit raw": (41.5, 0.601, "left"),
        "Torsional Diffusion": (41.5, 0.629, "left"),
        "LoQI": (26, 0.579, "left"),
        "ChEMBL3D-PB": (25, 0.530, "left"),
        "Qwen 1.7B FSQ": (58, 0.500, "right"),
    },
    "plinder": {
        "RDKit minimized": (94, 0.534, "right"),
        "RDKit raw": (156, 0.585, "left"),
        "Torsion minimized": (133, 0.530, "left"),
        "Torsion raw": (347, 0.670, "right"),
        "LoQI": (122, 0.446, "left"),
        "Torsional Diffusion": (279, 0.410, "right"),
        "MCF drugs-L": (199, 0.499, "left"),
        "NExT-Mol DMT-L": (207, 0.457, "left"),
        "FlowR": (413, 0.493, "right"),
        "Qwen 1.7B FSQ": (336, 0.372, "left"),
    },
}


def proximity(ax, cohort):
    archive = DATA / "diversity-combined"
    if cohort == "plinder":
        points = pd.read_csv(archive / "plinder-points.csv").rename(
            columns={"name": "display", "mat_r": "distance"}
        )
        ax.set(xlim=(0, 470), ylim=(0.34, 0.705), ylabel="MAT-R (Å)", xticks=[0, 100, 200, 300, 400])
    else:
        points = pd.read_csv(archive / "casf-points.csv").rename(columns={"method": "display"})
        points = points[points.cohort == cohort]
        baseline = points[points.display == "ChEMBL3D-PB"].iloc[0]
        ax.axvline(baseline.clusters_0p5, color="#819199", ls="--", lw=0.9)
        ax.axhline(baseline.distance, color="#819199", ls="--", lw=0.9)
        ax.set(xlim=(15, 62), ylim=(0.45, 0.755), ylabel="Best RMSD (Å)", xticks=[20, 30, 40, 50, 60])
    ax.set_xlabel("Mean clusters at 0.5 Å")
    ax.grid()
    positions = LABEL_POSITIONS[cohort]
    assert set(points.display) == positions.keys() and len(points) == len(positions)
    styles = {name: (color, marker) for name, color, marker in PALETTE.values()}
    for r in points.itertuples():
        color, marker = styles[r.display]
        ax.scatter(
            r.clusters_0p5,
            r.distance,
            s=43,
            color=color,
            marker=marker,
            edgecolor="white",
            linewidth=0.65,
            zorder=4,
        )
        x, y, alignment = positions[r.display]
        name = r.display.replace("NExT-Mol DMT-L", "NExT-Mol").replace("Qwen 1.7B FSQ", "Qwen")
        ax.annotate(
            name,
            (r.clusters_0p5, r.distance),
            xytext=(x, y),
            ha=alignment,
            va="center",
            fontsize=8,
            color=INK,
            bbox={"facecolor": "white", "edgecolor": "none", "pad": 0.45},
            arrowprops={"arrowstyle": "-", "color": color, "lw": 0.75, "shrinkB": 3},
        )


def curves(plinder=False):
    fig = plt.figure(figsize=(7.6, 6.05 if plinder else 6.45))
    grid = fig.add_gridspec(
        2, 2, left=0.092, right=0.963, top=0.932, bottom=0.148, hspace=0.48, wspace=0.34
    )
    if plinder:
        top = fig.add_subplot(grid[0, :])
        top.set_title("A   PLINDER  ·  22 molecules", loc="left", pad=8)
        proximity(top, "plinder")
        d = pd.read_csv(DATA / "plinder-sampling/plinder-curves.csv")
        names = [
            METHODS[0].removesuffix("_fixed"),
            "loqi_druglike",
            "flowr_druglike",
            "nextmol_dmt_l_druglike",
        ]
    else:
        sources = [
            SAMPLING / "recovery_curves.csv",
            DATA / "core-ref-protocol/ref/recovery_curves.csv",
        ]
        names = METHODS
        for j, cohort in enumerate(["core", "ref"]):
            top = fig.add_subplot(grid[0, j])
            top.set_title(
                ["A   CASF core  ·  94 entries", "B   PDBbind ref  ·  1,044 entries"][j],
                loc="left",
                pad=8,
            )
            proximity(top, cohort)

    for j in range(2):
        ax = fig.add_subplot(grid[1, j])
        log_scale(ax)
        if plinder:
            ax.set_title(["B   Reference coverage", "C   Nearest distance"][j], loc="left", pad=8)
            ax.set(
                xlabel="Supplied conformers sampled",
                ylabel=["Expected coverage (%)", "Expected MAT-R (Å)"][j],
            )
            col = ["coverage", "mat_r"][j]
        else:
            d = pd.read_csv(sources[j]).query("threshold == 0.75")
            ax.set_title(["C   CASF core", "D   PDBbind ref"][j], loc="left", pad=8)
            ax.set(xlabel="Candidates per ligand", ylabel="Expected recovery (%)", ylim=(39, 98))
            col = "recovery"
        for i, name in enumerate(names):
            x = d[d.method == name].sort_values("budget")
            assert len(x) == x.budget.nunique() == 63
            y = x[col] * (1 if col == "mat_r" else 100)
            ax.plot(
                x.budget,
                y,
                lw=1.85,
                color=COLORS[i],
                label=LABELS[i],
                linestyle=["-", "-", "--", "-."][i],
                marker=PALETTE[METHODS[i].removesuffix("_fixed")][2],
                markevery=np.where(x.budget.isin([10, 100, 1000]))[0].tolist(),
                ms=5,
                clip_on=False,
            )
        if not plinder:
            ref = json.loads(sources[j].with_name("reference.json").read_text())
            ax.axhline(
                100 * ref["hit_rates"]["0.75"],
                color=INK,
                ls=(0, (3, 2)),
                label="ChEMBL3D-PB",
                lw=1.1,
                zorder=1,
            )
    fig.legend(
        *ax.get_legend_handles_labels(),
        loc="lower center",
        ncol=5,
        fontsize=9,
        frameon=False,
        columnspacing=1.7,
    )
    save(fig, "plinder-budget" if plinder else "reference-budget")


def flexibility():
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.6, 3.15), gridspec_kw={"width_ratios": [1.12, 1]})
    fig.subplots_adjust(left=0.085, right=0.975, bottom=0.26, top=0.852, wspace=0.39)
    rules = pd.read_csv(DATA / "casf-saturation-policy/policy-summary.csv")
    log_scale(a)
    a.set_title("A   Diminishing novelty", loc="left", pad=9)
    a.set(
        xlabel="Attempts per ligand",
        ylabel="Ligands adding ≤5 states (%)",
        ylim=(-3, 104),
        yticks=[0, 25, 50, 75, 100],
    )
    a.axhline(75, color=INK, ls="--", lw=1.1)
    for i, (bonds, stop) in enumerate([(2, 10), (3, 90), (4, 700), (5, None)]):
        d = rules[(rules.policy == "qwen90_loqi10") & (rules.rotatable_bonds_strict == bonds)]
        x = d.budget_attempts.to_numpy()
        y = 100 * d.fraction_ligands_at_most_cutoff.to_numpy()
        valid = x[np.logical_and.accumulate((y >= 75)[::-1])[::-1]]
        assert (valid[0] if len(valid) else None) == stop
        color = ["#0072B2", "#00866B", "#CE6428", "#98568F"][i]
        a.plot(
            x,
            y,
            lw=1.6,
            color=color,
            marker=["o", "s", "^", "D"][i],
            label=f"{bonds} bonds",
            ms=3.3,
            markevery=3,
            clip_on=False,
        )
        if stop:
            a.scatter(
                stop,
                y[x == stop],
                c=color,
                s=46,
                edgecolors="white",
                linewidths=0.8,
                zorder=4,
                clip_on=False,
            )
    a.legend(
        ncol=4,
        frameon=False,
        loc="upper center",
        bbox_to_anchor=(0.5, -0.29),
        columnspacing=0.8,
        handlelength=1.3,
        handletextpad=0.3,
        fontsize=8,
    )
    changes = pd.read_csv(HERE / "contrasts.csv").set_index("contrast")
    b.set_title("B   Change in recovery", loc="left", pad=9)
    b.set(
        xlim=(-8, 8),
        ylim=(-0.5, 3.5),
        xlabel="Tiered minus even (percentage points)",
        xticks=[-8, -4, 0, 4, 8],
    )
    b.set_yticks([3, 2, 1, 0], ["0–2", "3", "4", "≥5"])
    b.set_ylabel("Strict rotatable bonds")
    b.grid(axis="x")
    b.axvline(0, color=INK, lw=0.9)
    for j, k in enumerate([10, 90, 700, 1000]):
        line = changes.loc[f"tier {k}"]
        delta = line.difference_pp
        b.errorbar(
            delta,
            3 - j,
            xerr=[[delta - line.lower], [line.upper - delta]],
            fmt="o",
            color="#00685e" if delta > 0 else "#995320",
            lw=1.5,
            capsize=3.4,
            ms=6,
        )
        b.text(
            1 if delta < 0 else -1,
            3 - j,
            f"{delta:+.2f}",
            ha="left" if delta < 0 else "right",
            va="center",
            fontsize=9,
        )
    save(fig, "flexibility-novelty")


if __name__ == "__main__":
    breadth()
    curves()
    curves(plinder=True)
    flexibility()
