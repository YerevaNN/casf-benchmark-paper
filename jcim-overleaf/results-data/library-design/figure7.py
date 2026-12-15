"""Production sample at the executed budgets, using the saved per-structure results."""

from pathlib import Path

import matplotlib as mpl
import numpy as np
import pandas as pd

mpl.use("Agg")
import matplotlib.pyplot as plt

from tables import row, table

root = Path(__file__).resolve().parents[2]
d = pd.read_csv(Path(__file__).resolve().parent / "data/figure-7.csv", dtype={"bin": str})
groups = ["0-2", "3", "4", "5-6", "7-8", "9+"]
labels = ["0–2", "3", "4", "5–6", "7–8", "≥9"]
assert d.ligand_id.nunique() == len(d) == 600 and d.groupby("bin").size().eq(100).all()
assert d.groupby(["bin", "size_block"]).size().eq(20).all()
assert d.passing_clusters.eq(d.q_only_clusters + d.both_clusters + d.l_only_clusters).all()
assert d.passing_clusters.le(d.passing).all() and d.saved_clusters.ge(1).all()
assert d.passing_clusters.eq(0).equals(d.passing.eq(0))
d["retention"] = 100 * d.represented_after_checks / d.saved_clusters
d["extra_l"] = d.q_first - d.q_separate
d["extra_q"] = d.l_first - d.l_separate
d["zero"] = d.passing_clusters.eq(0)
d["n_attempts"] = d.q_attempts + d.l_attempts
d["has_l_only"] = d.l_only_clusters.gt(0)
summary = []
for group in groups:
    x = d.loc[d.bin == group]
    assert x.n_attempts.nunique() == 1
    pcts = (
        100
        * x[["q_only_clusters", "both_clusters", "l_only_clusters"]].sum()
        / x.passing_clusters.sum()
    )
    summary.append(
        {
            "bin": group,
            "n": len(x),
            "attempts": x.n_attempts.iloc[0],
            "saved": x.saved.sum(),
            "passing": x.passing.sum(),
            "zero_pass": x.zero.sum(),
            "median_saved_clusters": x.saved_clusters.median(),
            "q1": x.passing_clusters.quantile(0.25),
            "median": x.passing_clusters.median(),
            "q3": x.passing_clusters.quantile(0.75),
            "mean_retention_pct": x.retention.mean(),
            "q_only_pct": pcts.iloc[0],
            "both_pct": pcts.iloc[1],
            "l_only_pct": pcts.iloc[2],
            "molecules_with_l_only_cluster": x.has_l_only.sum(),
            "mean_q_first": x.q_first.mean(),
            "mean_l_first": x.l_first.mean(),
            "mean_mixed": x.passing_clusters.mean(),
            "mean_extra_l": x.extra_l.mean(),
            "mean_extra_q": x.extra_q.mean(),
            "mean_pass_q_matched": x.q_matched.mean(),
            "mean_pass_l_matched": x.l_separate.mean(),
            "matched_attempts": x.match_slots.iloc[0],
        }
    )
a = pd.DataFrame(summary)
a.to_csv(Path(__file__).resolve().parent / "data/figure-7-summary.csv", index=False)
print(a.round(2).to_string(index=False))
print(d[["saved", "passing", "zero"]].sum(), len(d[d.total_atom_count >= 128]))
ink = "#142f43"
muted = "#425f70"
grid = "#d6e2e4"
teal = "#006e68"
blue = "#0072B2"
orange = "#ce5b22"
mpl.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "pdf.fonttype": 42,
        "font.size": 9.5,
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
        "axes.spines.right": False,
        "axes.spines.top": False,
    }
)
fig = plt.figure(figsize=(8.7, 6.0))
g = fig.add_gridspec(
    2,
    2,
    left=0.093,
    right=0.97,
    bottom=0.11,
    top=0.891,
    width_ratios=[0.87, 1.13],
    height_ratios=[1.32, 1],
    hspace=0.78,
    wspace=0.345,
)
ax = fig.add_subplot(g[0, :])
b = fig.add_subplot(g[1, 0])
c = fig.add_subplot(g[1, 1])
ax.set_title("A    Passing clusters per structure", loc="left", pad=28)
ax.text(
    1, 1.20, "100 structures per group", transform=ax.transAxes, ha="right", fontsize=9.2, color=muted
)
ax.set(ylim=(-0.25, 7.43), xlim=(-0.5, 5.5))
ax.set_ylabel("Clusters at 0.5 Å")
ticks = [0, 1, 3, 10, 30, 100, 300, 1000]
ax.set_yticks(np.log1p(ticks), ["0", "1", "3", "10", "30", "100", "300", "1,000"])
ax.set_xticks(range(6), [lab + "\n" + f"{n:,}" for lab, n in zip(labels, a.attempts)])
ax.tick_params(axis="x", length=0, pad=6)
ax.tick_params(axis="y", length=2, labelsize=8.6)
ax.text(
    -0.013,
    -0.084,
    "Bonds\nAttempts",
    transform=ax.transAxes,
    ha="right",
    va="top",
    fontsize=8.8,
    color=muted,
    linespacing=1.24,
)
ax.grid(axis="y")
rng = np.random.default_rng(7353)
for j, grp in enumerate(groups):
    x = d.loc[d.bin == grp]
    jit = rng.uniform(-0.24, 0.24, len(x))
    y = x.passing_clusters.to_numpy()
    ax.scatter(j + jit, np.log1p(y), s=10, color=teal, edgecolors="none", alpha=0.41)
    ax.scatter(
        j + jit[y == 0],
        np.zeros((y == 0).sum()),
        s=14,
        color="#b43c25",
        edgecolors="white",
        lw=0.3,
        zorder=3,
    )
    q1, med, q3 = np.log1p(np.percentile(y, [25, 50, 75]))
    ax.plot([j, j], [q1, q3], color=ink, linewidth=3.2, solid_capstyle="round")
    ax.plot([j - 0.13, j + 0.13], [med, med], color="white", linewidth=4.5)
    ax.plot([j - 0.13, j + 0.13], [med, med], color=ink, linewidth=2.4)
    ax.text(
        j,
        1.042,
        f"{a.loc[j, 'median']:g}",
        ha="center",
        transform=ax.get_xaxis_transform(),
        weight="bold",
        fontsize=9.5,
        color=teal,
    )
ax.text(-0.013, 1.042, "Median", transform=ax.transAxes, ha="right", fontsize=8.7, color=muted)
b.set_title("B    Saved clusters retained", loc="left", pad=12)
c.set_title("C    Source of passing clusters", loc="left", pad=12)
for ax2 in (b, c):
    ax2.set(xlim=(0, 100), ylim=(5.55, -0.6))
    ax2.set_yticks(range(6), labels)
    ax2.tick_params(length=0, pad=4, labelsize=8.9)
    ax2.set_xticks([0, 25, 50, 75, 100])
    ax2.spines["left"].set_visible(False)
    ax2.set_xlabel(
        "Mean retained per structure (%)" if ax2 is b else "Share of clusters (%)", labelpad=6
    )
    ax2.grid(axis="x")
b.set_ylabel("Rotatable bonds", labelpad=9)
for j, val in enumerate(a.mean_retention_pct):
    b.barh(j, 100, color="#e1ebee", height=0.565)
    b.barh(j, val, color=teal, height=0.565)
    b.text(
        val - 2, j, f"{val:.1f}", va="center", ha="right", fontsize=8.9, color="white", weight="bold"
    )
left = np.zeros(6)
for col, color, label in [
    ("q_only_pct", blue, "Qwen only"),
    ("both_pct", "#79b8ad", "Both"),
    ("l_only_pct", orange, "LoQI only"),
]:
    c.barh(np.arange(6), a[col].values, left=left, color=color, height=0.57, label=label)
    left += a[col].values
for j, z in a.iterrows():
    c.text(
        2.2,
        j,
        f"{z.q_only_pct:.1f}",
        ha="left",
        va="center",
        fontsize=8.6,
        color="white",
        weight="bold",
    )
    c.text(
        102.3,
        j,
        f"{z.l_only_pct:.1f}",
        ha="left",
        va="center",
        fontsize=8.6,
        color="#ad4714",
        weight="bold",
    )
c.set_xlim(0, 110)
c.legend(
    loc="lower center",
    bbox_to_anchor=(0.48, -0.528),
    ncol=3,
    fontsize=8.6,
    frameon=False,
    columnspacing=1.15,
    handlelength=1,
    handletextpad=0.5,
)

g.update(bottom=0.158)
fig.savefig(root / "figures/figure-7.pdf", metadata={"CreationDate": None})
plt.close(fig)
body = []
tex_labels = ["0--2", "3", "4", "5--6", "7--8", r"$\geq$9"]
for i, z in a.iterrows():
    body.append(
        row(
            [
                tex_labels[i],
                f"{z.zero_pass:.0f}",
                f"{z.mean_mixed:.1f}",
                f"{z.mean_q_first:.1f}",
                f"{z.mean_l_first:.1f}",
                f"{z.matched_attempts:.0f}",
                f"{z.mean_pass_q_matched:.1f}",
                f"{z.mean_pass_l_matched:.1f}",
            ]
        )
    )
table(
    "support-sample",
    "production-diversity-controls",
    "Order sensitivity and equal-attempt comparisons in the production sample.",
    ["Bonds", r"No pass", r"Mixed", r"Qwen first", r"LoQI first", r"Attempts", r"Qwen", r"LoQI"],
    body,
    r"""Each group contains 100 structures. No pass counts structures with zero passing conformers. Joint columns report mean passing clusters per structure in a single reproducible shuffled order and with each generator first, preserving within-source order. For the separate-source comparison, we used all LoQI attempts and averaged 20 random Qwen subsets of equal attempt count per structure. Rejected or missing attempts yield no conformer. Empty passing ensembles contribute zero clusters.""",
    r"""& & \multicolumn{3}{c}{\textbf{Joint, executed budgets}} & \multicolumn{3}{c}{\textbf{Equal attempts per source}} \\
\cmidrule(lr){3-5}\cmidrule(lr){6-8}""",
    size="footnotesize",
)
