"""Render benchmark stopping budgets and diversity in the ChEMBL34 production sample."""

import json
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
ink = "#142E43"
muted = "#425f70"
grid = "#d6e2e4"
teal = "#006e68"
generator_colors = json.loads((root / "sampling-data/palette.json").read_text())
blue = generator_colors["qwen_1p7b_v2_coordtoken_step41054"][1]
orange = generator_colors["loqi_raw"][1]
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
# Apply the stopping rule at each exact bond count before combining adjacent groups.
policy_dir = root / "results-data/casf-saturation-policy"
ref = pd.read_csv(policy_dir / "per-ligand.csv").query("policy == 'qwen90_loqi10'").copy()
assert ref.threshold_angstrom.eq(0.75).all() and ref.next_batch_attempts.eq(100).all()
bonds = "rotatable_bonds_strict"
ref["met"] = ref.new_states_in_next_batch.le(5)
tested = ref.groupby(["budget_attempts", bonds]).met.mean().unstack()
counts = ref.groupby(bonds).ligand_id.nunique()
assert counts.sum() == 1044 and tested.notna().all().all()
sustained = tested.iloc[::-1].cummin().iloc[::-1].ge(0.75)
stops = sustained.idxmax().where(sustained.any())
cap = tested.index.max()
assert stops.dropna().to_dict() == {0: 10, 1: 10, 2: 10, 3: 90, 4: 700}
assert cap == 1000 and (stops.fillna(cap) * counts).sum() == 496230

# Panels A and B use the benchmark allocation. Panel C uses the production sample.
palette = ["#008279", "#126AA1", "#BF5A22", "#718295"]
tiers = [("0–2", [0, 1, 2]), ("3", [3]), ("4", [4]), ("≥5", counts.index[counts.index >= 5])]
fig = plt.figure(figsize=(6.5, 4.56))
ax = fig.add_axes([0.088, 0.62, 0.413, 0.252])
budget_panel = fig.add_axes([0.548, 0.542, 0.438, 0.344])
sample = fig.add_axes([0.088, 0.114, 0.895, 0.292])
fig.text(0.023, 0.957, "A   Diminishing returns on PDBbind ref", fontsize=9.1, weight="bold")
fig.text(
    0.023, 0.909, "Ligands adding ≤5 new states in the next 100 attempts", color=muted, fontsize=7.35
)
fig.text(0.546, 0.957, "B   Selected sampling budgets", fontsize=9.1, weight="bold")
fig.text(0.546, 0.909, "Attempts per ligand at a 9:1 Qwen/LoQI ratio", color=muted, fontsize=7.35)
ax.set_xscale("log")
ax.set_xlim(8.8, 1160)
ax.set_ylim(-2, 104)
ax.set_xticks([10, 30, 100, 300, 1000], ["10", "30", "100", "300", "1,000"])
ax.xaxis.set_minor_locator(mpl.ticker.NullLocator())
ax.set_yticks([0, 25, 50, 75, 100], ["0%", "25%", "50%", "75%", "100%"])
ax.tick_params(pad=3, length=0, labelsize=7.1)
ax.grid(axis="y", lw=0.55)
ax.set_xlabel("Attempts per ligand  (0.75 Å state threshold)", fontsize=7.45, labelpad=5)
ax.axhline(75, color=ink, lw=1.05, ls=(0, (3, 2)), zorder=2)
offsets = {2: (3, -10), 3: (-5, 6), 4: (4, -12)}
for color, (_, members) in zip(palette, tiers):
    for rb in members:
        y = 100 * tested[rb]
        prominent = 2 <= rb <= 5
        ax.plot(
            tested.index,
            y,
            color=color,
            lw=1.5 if prominent else 0.75,
            alpha=1 if prominent else 0.5,
            zorder=3 if prominent else 1,
        )
        k = stops.loc[rb]
        if pd.isna(k):
            continue
        ax.scatter(k, y.loc[k], s=27 if prominent else 12, c=color, ec="white", lw=0.65, zorder=5)
        if rb in offsets:
            ax.annotate(
                f"{int(k)}",
                (k, y.loc[k]),
                xytext=offsets[rb],
                ha="center",
                textcoords="offset points",
                fontsize=7.7,
                weight="bold",
                color=color,
                bbox={"fc": "white", "ec": "none", "alpha": 0.9, "pad": 0.55},
                zorder=6,
            )

budget_panel.set_axis_off()
budget_panel.set_xlim(0, 100)
budget_panel.set_ylim(100, 0)
columns = [11, 34, 58, 85]
for x, label in zip(columns, ["Bonds", "Ligands", "Budget", "Qwen + LoQI"]):
    budget_panel.text(x, 7, label, color=muted, fontsize=7.35, ha="center", va="center")
budget_panel.axhline(14, lw=0.65, color=grid)
for i, (label, members) in enumerate(tiers):
    budgets = stops.loc[members].fillna(cap).unique()
    assert len(budgets) == 1
    k = int(budgets[0])
    allocations = ref.loc[ref[bonds].isin(members) & ref.budget_attempts.eq(k)]
    assert (
        allocations.qwen_attempts.eq(9 * k // 10).all() and allocations.loqi_attempts.eq(k // 10).all()
    )
    capped = stops.loc[members].isna().all()
    cells = [
        label,
        str(counts.loc[members].sum()),
        f"{k:,}" + ("*" if capped else ""),
        f"{9 * k // 10} + {k // 10}",
    ]
    y = 21.5 + i * 15
    if i % 2 == 0:
        budget_panel.add_patch(plt.Rectangle((0, y - 7.4), 100, 14.8, fc="#F1F5F8", ec="none"))
    budget_panel.plot([1, 7.3], [y, y], lw=1.8, c=palette[i], solid_capstyle="round")
    for j, (x, cell) in enumerate(zip(columns, cells)):
        emphasized = j in (0, 2)
        budget_panel.text(
            15 if j == 0 else x,
            y,
            cell,
            ha="center",
            va="center",
            fontsize=7.9,
            weight="bold" if emphasized else "normal",
            color=palette[i] if emphasized else ink,
        )
budget_panel.axhline(74, color=grid, lw=0.65)
budget_panel.text(0, 84, "* 1,000 was the cap. No group with ≥5 bonds", color=muted, fontsize=7.1)
budget_panel.text(0, 94, "   met the 75% rule by that budget.", color=muted, fontsize=7.1)

fig.text(0.023, 0.487, "C   ChEMBL34 clusters after structural validation", weight="bold", fontsize=9.1)
fig.text(0.982, 0.487, "100 structures per group", ha="right", fontsize=7.5, color=muted)
sample.set_xlim(-0.5, 5.5)
sample.set_ylim(-0.27, np.log1p(1530))
ticks = [0, 1, 3, 10, 30, 100, 300, 1000]
sample.set_yticks(np.log1p(ticks), [f"{t:,}" for t in ticks])
sample.set_ylabel("Clusters at 0.5 Å", fontsize=7.65)
sample.set_xticks(range(6), labels)
sample.set_xlabel("Strict rotatable bonds", fontsize=7.65, labelpad=4)
sample.tick_params(length=0, labelsize=7.35, pad=4)
assert a.attempts.iloc[3:].nunique() == 1
sample.axvspan(2.5, 5.5, fc="#F3F7FA", ec="none", zorder=0)
sample.grid(axis="y", lw=0.55)
sample.text(-0.01, 1.046, "Median", transform=sample.transAxes, ha="right", fontsize=7.25, color=muted)
rng = np.random.default_rng(7353)
for j, group in enumerate(groups):
    y = d.loc[d.bin == group, "passing_clusters"].to_numpy()
    jitter = rng.uniform(-0.24, 0.24, len(y))
    sample.scatter(j + jitter, np.log1p(y), s=6.4, color=teal, edgecolors="none", alpha=0.39)
    sample.scatter(
        j + jitter[y == 0],
        np.zeros((y == 0).sum()),
        s=10.8,
        color="#B43C25",
        edgecolors="white",
        lw=0.3,
        zorder=3,
    )
    q1, med, q3 = np.log1p(np.percentile(y, [25, 50, 75]))
    sample.plot([j, j], [q1, q3], color=ink, lw=2.4, solid_capstyle="round")
    sample.plot([j - 0.13, j + 0.13], [med, med], color="white", lw=3.6)
    sample.plot([j - 0.13, j + 0.13], [med, med], color=ink, lw=1.8)
    sample.text(
        j,
        1.046,
        f"{a.loc[j, 'median']:g}",
        ha="center",
        transform=sample.get_xaxis_transform(),
        fontsize=7.9,
        weight="bold",
        color=teal,
    )
fig.savefig(root / "figures/figure-7.pdf", metadata={"CreationDate": None})
plt.close(fig)

# Retention and source shares describe the production sample only.
fig, (b, c) = plt.subplots(1, 2, figsize=(8.7, 2.72), gridspec_kw={"width_ratios": [0.87, 1.13]})
fig.subplots_adjust(left=0.093, right=0.97, top=0.824, bottom=0.315, wspace=0.345)
b.set_title("A    Saved clusters retained", loc="left", pad=12)
c.set_title("B    Source of passing clusters", loc="left", pad=12)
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

fig.savefig(root / "figures/supporting/production-cluster-retention.pdf", metadata={"CreationDate": None})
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
    "Order sensitivity and equal-attempt comparisons in the stratified sample of 600 production structures.",
    ["Bonds", r"No pass", r"Shuffled", r"Qwen first", r"LoQI first", r"Attempts", r"Qwen", r"LoQI"],
    body,
    r"""Each group contains 100 structures. No pass counts structures with zero passing conformers. Joint columns report mean passing clusters per structure in a single reproducible shuffled order and with each generator first, preserving within-source order. For the separate-source comparison, we used all LoQI attempts and averaged 20 random Qwen subsets of equal attempt count per structure. Rejected or missing attempts yield no conformer. Empty passing ensembles contribute zero clusters.""",
    r"""& & \multicolumn{3}{c}{\textbf{Joint, executed budgets}} & \multicolumn{3}{c}{\textbf{Equal attempts per source}} \\
\cmidrule(lr){3-5}\cmidrule(lr){6-8}""",
)
