"""Render the primary benchmark exhibits from portable tables. Run from any directory."""

import json
from pathlib import Path

import matplotlib as mpl
import numpy as np
import pandas as pd

mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D
from matplotlib.ticker import NullLocator

ROOT = Path(__file__).resolve().parents[2]
d = ROOT / "figures"
data = Path(__file__).resolve().parent / "data"
palette = json.loads((data / "palette.json").read_text())
mpl.rcParams.update(
    {"axes.spines.top": False, "axes.spines.right": False, "font.family": "DejaVu Sans"}
)
ink = "#142f43"
muted = "#486477"
grid = "#d6e2e4"
teal = "#006c69"
mpl.rcParams.update(
    {
        "font.size": 10,
        "axes.titlesize": 11,
        "text.color": ink,
        "axes.titlecolor": ink,
        "axes.labelcolor": ink,
        "axes.edgecolor": "#9aafb8",
        "xtick.color": muted,
        "ytick.color": muted,
        "grid.color": grid,
        "axes.titleweight": "bold",
        "axes.linewidth": 0.7,
        "grid.linewidth": 0.65,
        "axes.axisbelow": True,
        "pdf.fonttype": 42,
    }
)


def save(f, num):
    target = d / ("figure-" + num[1:]) if num.startswith("f") else d / num
    f.savefig(target.with_suffix(".pdf"), metadata={"CreationDate": None}, dpi=350)
    plt.close(f)


INK = ink
PALETTE = palette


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

    points = pd.read_csv(data / "figure-1.csv").rename(columns={"method": "display"})
    points = points[points.cohort == cohort]
    if cohort == "plinder":
        ax.set(xlim=(0, 470), ylim=(0.34, 0.705), ylabel="MAT-R (Å)", xticks=[0, 100, 200, 300, 400])
    else:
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


fig = plt.figure(figsize=(8.55, 6.24))
gs = fig.add_gridspec(
    2,
    2,
    height_ratios=[1, 1.05],
    left=0.093,
    right=0.982,
    top=0.93,
    bottom=0.108,
    hspace=0.56,
    wspace=0.3,
)
for j, (co, title) in enumerate(
    [
        ("plinder", "A    PLINDER   ·   22 ligands   /   supplied ensembles"),
        ("core", "B    CASF core   ·   94 entries"),
        ("ref", "C    PDBbind ref   ·   1,044 entries"),
    ]
):
    a = fig.add_subplot(gs[0, :] if j == 0 else gs[1, j - 1])
    proximity(a, co)
    a.set_title(title, loc="left", pad=10)
    a.tick_params(axis="both", length=2.5, labelsize=9)
    a.set_xlabel("Mean clusters at 0.5 Å")
    for t in a.texts:
        t.set_fontsize(8.7 if j == 0 else 8.3)
save(fig, "f1")
t = pd.read_csv(data / "figure-2.csv")
q = t[t.label.eq("qwen_1p7b_v2_coordtoken_step41054")].set_index("name", verify_integrity=True)
l = t[t.label.eq("loqi_druglike")].set_index("name", verify_integrity=True)
order = (q.cov_r_075 - l.cov_r_075).sort_index().sort_values(ascending=False, kind="stable").index
q = q.loc[order]
l = l.loc[order]
assert len(q) == 22 and (l.num_true_confs == q.num_true_confs).all()
fig, axs = plt.subplots(1, 2, figsize=(8.15, 6.26), sharey=True)
fig.subplots_adjust(left=0.232, right=0.981, top=0.895, bottom=0.225, wspace=0.15)
blue = "#0072b2"
orange = "#cb561f"
navy = "#102D43"
for i, (ax, attr, title) in enumerate(
    zip(
        axs,
        ["cov_r_075", "cov_p_075"],
        ["A    Bound references recovered", "B    Generated samples near a reference"],
    )
):
    ax.set_title(title, fontsize=9.25, weight="bold", color=navy, pad=10, loc="left")
    ax.set_ylim(21.5, -0.5)
    ax.set_xlim(-3.5, 103.5)
    ax.set_xticks(range(0, 101, 25), [str(x) + "%" for x in range(0, 101, 25)])
    ax.set_yticks(range(22), [f"{name}  ({int(q.loc[name, 'num_true_confs'])})" for name in order])
    ax.tick_params(axis="both", length=0, pad=5, labelsize=8.3)
    for tick in ax.get_yticklabels():
        if tick.get_text().startswith(("Imatinib", "Amprenavir")):
            tick.set_fontweight("bold")
    ax.set_axisbelow(True)
    ax.grid(axis="x", color="#d4dfe5", lw=0.6)
    for j, name in enumerate(order):
        if j % 2 == 0:
            ax.axhspan(j - 0.5, j + 0.5, color="#F2F6F7", lw=0, zorder=-1)
        a, b = q.loc[name, attr] * 100, l.loc[name, attr] * 100
        ax.plot([a, b], [j, j], color="#92aab7", lw=1.35)
        if abs(a - b) < 0.0001:
            ax.plot(a, j, "D", color="#52606D", ms=4.45, zorder=4)
        else:
            dy = 0.12 if abs(a - b) < 3.6 else 0
            ax.plot(a, j - dy, "o", mec="white", mew=0.35, ms=5.7, color=blue, zorder=4)
            ax.plot(b, j + dy, "s", mec="white", mew=0.35, ms=5.2, color=orange, zorder=4)
    for edge in ax.spines.values():
        edge.set_visible(False)
fig.text(0.026, 0.95, "PLINDER-22", weight="bold", color="#006d68", size=10.5)
fig.text(0.026, 0.914, "Ligand (references)", color="#455e70", size=8.4)
fig.legend(
    [
        Line2D([0], [0], color=c, ls="none", marker=m, ms=5.6)
        for c, m in [(blue, "o"), (orange, "s"), ("#52606D", "D")]
    ],
    ["Qwen 1.7B FSQ", "LoQI", "Equal values"],
    ncol=3,
    frameon=False,
    loc="upper center",
    bbox_to_anchor=(0.614, 1.009),
    handletextpad=0.2,
    columnspacing=1.65,
    fontsize=8.6,
)

counts = pd.read_csv(data / "figure-2-overlap.csv", index_col=0).sum(axis=0)
assert counts.sum() == 1067
bar = fig.add_axes([0.027, 0.028, 0.945, 0.112])
bar.set(xlim=(0, 1067), ylim=(0, 1))
bar.axis("off")
bar.text(
    0, 1, "C    Overlap across 1,067 experimental references", fontsize=9.4, weight="bold", va="top"
)
start = 0
for k, (label, color, value) in enumerate(
    zip(counts.index, [teal, blue, orange, "#9baab5"], counts.values)
):
    bar.barh(0.56, value, left=start, height=0.24, color=color, edgecolor="white", lw=0.8)
    start += value
    x = [0, 240, 523, 810][k]
    bar.scatter(x + 7, 0.13, s=36, marker="s", color=color)
    bar.text(x + 34, 0.13, f"{label}   {value}", va="center", fontsize=9.2)
save(fig, "f2")
keys = [
    "qwen_1p7b_v2_coordtoken_step41054_fixed",
    "loqi_raw_fixed",
    "flowr_raw_fixed",
    "nextmol_dmt_l_raw_fixed",
]
names = ["Qwen", "LoQI", "FlowR", "NExT-Mol"]
colors = [palette[k.removesuffix("_fixed")][1] for k in keys]
fig, axs = plt.subplots(2, 2, figsize=(8.5, 5.55))
fig.subplots_adjust(left=0.088, right=0.966, top=0.92, bottom=0.192, wspace=0.30, hspace=0.52)
curves = pd.read_csv(data / "figure-3.csv")
for j, ax in enumerate(axs.flat):
    title = [
        "A    PLINDER   /   Coverage",
        "B    PLINDER   /   MAT-R",
        "C    CASF core   /   Recovery",
        "D    PDBbind ref   /   Recovery",
    ][j]
    ax.set_title(title, loc="left", pad=8)
    df = curves[curves.cohort == ["plinder", "plinder", "core", "ref"][j]]
    if j > 1:
        ax.axhline(100 * df.baseline.iloc[0], lw=1.2, color="#596370", ls=(0, (4, 3)), zorder=1)
    for i, k in enumerate(names):
        z = df.loc[df.method == k].sort_values("budget")
        assert len(z) == 63
        values = z.mat_r if j == 1 else 100 * z.recovery
        ax.plot(
            z.budget,
            values,
            marker=palette[keys[i].removesuffix("_fixed")][2],
            markevery=np.where(z.budget.isin([10, 100, 1000]))[0].tolist(),
            label=k,
            color=colors[i],
            ls=["-", "-", "--", "-."][i],
            ms=5,
            lw=1.9,
            clip_on=False,
        )
    ax.set_xscale("log")
    ax.set_xticks([10, 30, 100, 300, 1000], ["10", "30", "100", "300", "1,000"])
    ax.set_xlim(10, 1000)
    ax.set_xlabel("Supplied conformers" if j <= 1 else "Candidate budget", labelpad=3)
    ax.xaxis.set_minor_locator(NullLocator())
    ax.set_ylabel(["Coverage (%)", "Mean distance (Å)", "Recovery (%)", "Recovery (%)"][j], labelpad=3)
    if j != 1:
        ax.set_ylim(39, 99)
        ax.set_yticks(range(40, 100, 10))
    ax.tick_params(axis="both", labelsize=9, length=2)
    ax.grid()
handles, labels = axs[0, 0].get_legend_handles_labels()
fig.legend(
    handles + [Line2D([0, 1], [0, 0], ls=(0, (4, 3)), color="#596370")],
    labels + ["Stored ChEMBL3D-PB"],
    loc="lower center",
    ncol=5,
    fontsize=9.6,
    frameon=False,
    columnspacing=1.3,
)
save(fig, "f3")


panel = pd.read_csv(data / "figure-4.csv").iloc[:, 1:].to_numpy().T
labels = ["Qwen", "90:10", "75:25", "50:50", "25:75", "LoQI", "RDKit min."]
fig, axs = plt.subplots(1, 3, figsize=(8.6, 3.64), sharey=True)
fig.subplots_adjust(left=0.133, right=0.977, top=0.82, bottom=0.18, wspace=0.15)
for j, ax in enumerate(axs):
    ax.set_title(
        ["A    Whole ligand", "B    Pharmacophore", "C    Geometric breadth"][j],
        loc="left",
        pad=22,
        fontsize=10.6,
    )
    ax.text(
        0,
        1.045,
        ["22 ligands  ·  RMSD ≤ 0.75 Å", "19 ligands  ·  6 of 6 at 0.5 Å", "22 ligands  ·  0.5 Å"][j],
        transform=ax.transAxes,
        fontsize=8.2,
        color=muted,
    )
    ax.set_ylim(6.6, -0.58)
    ax.spines["left"].set_visible(False)
    ax.set_yticks(range(7), labels)
    ax.tick_params(axis="y", length=0, pad=8)
    ax.tick_params(axis="x", length=3, labelsize=9.2)
    x0, x1, xt = [
        (80, 104, [80, 85, 90, 95, 100]),
        (60, 105, [60, 70, 80, 90, 100]),
        (0, 365, [0, 100, 200, 300]),
    ][j]
    ax.set_xlim(x0, x1)
    ax.set_xticks(xt)
    ax.set_xlabel(["Coverage (%)", "Coverage (%)", "Mean clusters"][j])
    ax.grid(axis="x")
    for row, v in enumerate(panel[j]):
        if row == 1:
            ax.axhspan(row - 0.5, row + 0.5, color="#dcefee", zorder=-2)
        elif row == 3:
            ax.axhspan(row - 0.5, row + 0.5, color="#f0f4f6", zorder=-2)
        col = [colors[0], teal, muted, muted, muted, colors[1], "#6F7782"][row]
        ax.scatter(
            v,
            row,
            color=col,
            marker=["o", "D", "D", "D", "D", "s", "^"][row],
            s=37 if row == 1 else 29,
            zorder=3,
        )
        ax.annotate(
            f"{v:.1f}" + ("†" if row == 0 and j == 0 else ""),
            (v, row),
            xytext=(6, 0),
            textcoords="offset points",
            va="center",
            ha="left",
            fontsize=9.2,
            fontweight="bold" if row == 1 else "normal",
        )
    ax.axhline(5.5, color="#99abb3", lw=0.7)
axs[0].get_yticklabels()[1].set_fontweight("bold")
save(fig, "f4")

strata = pd.read_csv(data / "figure-5.csv")
order = [
    "rdkit_random_raw",
    "rdkit_random_minimized",
    "torsion_raw",
    "torsion_minimized",
    "torsional_diffusion_raw",
    "mcf_drugs_l_raw",
    "nextmol_dmt_l_raw",
    "flowr_raw",
    "qwen_1p7b_v2_coordtoken_step41054",
    "loqi_raw",
    "chembl3d_gt_pb",
]
cmap = LinearSegmentedColormap.from_list(
    "ocean", ["#f3f8fa", "#cae4e9", "#89c6ca", "#3a919a", "#064965"]
)
for cohort, out in [("ref", "f5"), ("core", "core")]:
    f, axs = plt.subplots(1, 2, figsize=(8.6, 4.88), sharey=True)
    f.subplots_adjust(left=0.213, right=0.99, top=0.89, bottom=0.237, wspace=0.115)
    for j, (ax, t) in enumerate(zip(axs, ["size", "rotors"])):
        dat = strata[(strata.descriptor == t) & (strata.cohort == cohort)]
        groups = ["<20", "20-29", "30-39", "40+"] if t == "size" else ["0-3", "4-6", "7-8", "9+"]
        labels = ["<20", "20–29", "30–39", "≥40"] if t == "size" else ["0–3", "4–6", "7–8", "≥9"]
        vals = dat.pivot(index="key", columns="group", values="value").loc[order, groups].to_numpy()
        sizes = dat.groupby("group").n.first().loc[groups].tolist()
        assert all(dat.groupby("group").n.nunique() == 1) and sum(sizes) == (
            1044 if cohort == "ref" else 94
        )
        print(cohort, t, groups, sizes)
        img = ax.imshow(vals, vmin=0, vmax=100, cmap=cmap, aspect="auto")
        for y, row in enumerate(vals):
            for x, v in enumerate(row):
                ax.text(
                    x,
                    y,
                    f"{v:.1f}" if np.isfinite(v) else "–",
                    ha="center",
                    va="center",
                    fontsize=9.2,
                    color="white" if v > 70 else ink,
                    weight="bold" if y in [8, 9] else "normal",
                )
        ax.set_xticks(
            range(4),
            [label + ("*" if n < 5 else "") + f"\n(n = {n})" for label, n in zip(labels, sizes)],
        )
        ax.set_yticks(range(11), [palette[k][0] for k in order])
        ax.tick_params(length=0, pad=6, labelsize=9)
        ax.set_title(["A    Heavy atoms", "B    Rotatable bonds"][j], loc="left", pad=9)
        for v in np.arange(0.5, 3.6, 1):
            ax.axvline(v, c="white", lw=0.8)
        for v in np.arange(0.5, 9.6, 1):
            ax.axhline(v, c="white", lw=0.8 if v != 9.5 else 3.1)
        for edge in ax.spines.values():
            edge.set_visible(False)
    for j in [8, 9]:
        axs[0].get_yticklabels()[j].set_fontweight("bold")
    cax = f.add_axes([0.38, 0.079, 0.41, 0.026])
    cb = f.colorbar(img, cax=cax, orientation="horizontal", ticks=[0, 25, 50, 75, 100])
    cb.outline.set_visible(False)
    cb.ax.tick_params(labelsize=8, length=0, pad=3)
    f.text(0.345, 0.083, "Recovery (%)", ha="right", fontsize=9)
    save(f, out)


def flexibility():
    fig, (a, b) = plt.subplots(1, 2, figsize=(8.5, 3.5), gridspec_kw={"width_ratios": [1.12, 1]})
    fig.subplots_adjust(left=0.085, right=0.975, bottom=0.26, top=0.852, wspace=0.39)
    rules = pd.read_csv(data / "figure-6.csv")
    log_scale(a)
    a.set_title("A   Fewer new geometric states", loc="left", pad=9)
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
        fontsize=8.8,
    )
    changes = pd.read_csv(data / "paired-contrasts.csv").set_index("contrast")
    b.set_title("B   Recovery at equal attempts", loc="left", pad=9)
    b.set(
        xlim=(-8, 8),
        ylim=(-0.5, 3.5),
        xlabel="Tiered minus even (percentage points)",
        xticks=[-8, -4, 0, 4, 8],
    )
    b.set_yticks([3, 2, 1, 0], ["0–2", "3", "4", "≥5"])
    b.set_ylabel("Rotatable bonds")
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
    save(fig, "f6")


flexibility()
