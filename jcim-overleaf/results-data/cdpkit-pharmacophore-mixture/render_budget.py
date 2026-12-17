"""Render Figure 6 from the shared-ligand coverage and diversity measurements."""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import Rectangle

HERE = Path(__file__).resolve().parent
PAPER = HERE.parents[1]
coverage = pd.read_csv(HERE / "coverage-primary.csv")
primary = coverage[
    (coverage.family == "shared_ligand")
    & (coverage.condition == "6/6")
    & (coverage.construction_count == 2)
    & (coverage.radius_angstrom == 0.5)
]
assert primary.queries.eq(601).all() and primary.molecules.eq(19).all()
diversity = pd.read_csv(HERE / "diversity-summary.csv").query("cluster_radius == 0.5")
key = ["recipe", "budget"]
df = primary.set_index(key)[["coverage"]].join(diversity.set_index(key)["clusters"]).sort_index()
example = pd.read_csv(HERE / "budget-examples.csv").set_index(key)
df = df.join(example)
assert len(df) == 32 and df.index.is_unique and df.notna().all().all()
check = pd.read_csv(HERE / "budget-ligands.csv")
gain = {m: check[m + "_clusters_1000"] - check[m + "_clusters_500"] for m in ("qwen", "loqi")}
assert len(check) == 22 and (gain["qwen"] > gain["loqi"]).all()
for method in gain:
    for budget in (500, 1000):
        np.testing.assert_allclose(
            check[f"{method}_clusters_{budget}"].mean(), df.loc[(method, budget), "clusters"]
        )
plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 8,
        "pdf.fonttype": 42,
    }
)
ink, muted, light = "#142E43", "#405568", "#D8E1E7"
blue, orange, teal = "#0072B2", "#CE6428", "#006E68"
W, H = 468, 317
fig = plt.figure(figsize=(W / 72, H / 72))
page = fig.add_axes([0, 0, 1, 1], xlim=(0, W), ylim=(H, 0))
page.axis("off")


def text(x, y, txt, size=8, weight="normal", color=ink, ha="left"):
    page.text(x, y, txt, fontsize=size, fontweight=weight, color=color, ha=ha, va="center")


def box(x, y, w, h, c):
    page.add_patch(Rectangle((x, y), w, h, color=c, lw=0))


def rule(x, x2, y, c=light, lw=0.55):
    page.plot([x, x2], [y, y], color=c, lw=lw, solid_capstyle="butt")


def title(x, y, letter, s):
    text(x, y, letter, 10.6, "bold")
    text(x + 14, y, s, 9.15, "bold")


# Budgets are discrete categories, with Qwen on the left throughout.
budgets = [20, 100, 500, 1000]
styles = {"qwen": blue, "loqi": orange}
for x, method, label in [(5, "qwen", "Qwen 1.7B FSQ"), (100, "loqi", "LoQI")]:
    box(x, 5, 8, 8, styles[method])
    text(x + 12, 9, label, 8.1, "bold")
text(464, 9, "Shared ligand queries  ·  6/6 features within 0.5 Å", 8.0, color=muted, ha="right")
for j, field in enumerate(["coverage", "clusters"]):
    shift = 236 * j
    title(4 + shift, 29, "AB"[j], ["Shared-ligand coverage", "Geometric diversity"][j])
    text(228 + shift, 29, ["19 ligands", "22 ligands"][j], 7.55, color=muted, ha="right")
    ax = fig.add_axes([(35 + shift) / W, (H - 137) / H, 191 / W, 94 / H])
    ax.set_xticks(range(4), labels=["20", "100", "500", "1,000"])
    ax.set_xlim(-0.54, 3.54)
    ax.minorticks_off()
    ax.set_ylabel(
        ["Expected coverage (%)", "Mean clusters per ligand"][j],
        fontsize=7.8,
        color=ink,
        labelpad=4,
    )
    ax.set_xlabel("Conformers per ligand", fontsize=8, color=ink, labelpad=2.8)
    ax.set_ylim([(0, 111), (0, 337)][j])
    ax.set_yticks([[0, 25, 50, 75, 100], [0, 100, 200, 300]][j])
    ax.set_axisbelow(True)
    ax.grid(axis="y", color=light, lw=0.6)
    for side, sp in ax.spines.items():
        sp.set_visible(side in ["bottom", "left"])
        sp.set_linewidth(0.55)
        sp.set_edgecolor("#99A9B4")
    ax.tick_params(axis="x", colors=muted, labelsize=7.45, pad=3, length=2, width=0.5)
    ax.tick_params(axis="y", colors=muted, labelsize=7.45, pad=3, length=0)
    for m, dx in [("qwen", -0.216), ("loqi", 0.216)]:
        series = df.loc[m, field].reindex(budgets).to_numpy() * (100 if j == 0 else 1)
        centers = np.arange(4) + dx
        ax.bar(centers, series, width=0.364, color=styles[m], zorder=3)
        for x, value in zip(centers, series):
            xpos = x
            if j and x > 2.5:
                xpos += np.sign(dx) * 0.045
            ax.annotate(
                f"{value:.1f}",
                (xpos, value),
                xytext=(0, 5.5),
                textcoords="offset points",
                ha="center",
                va="center",
                fontsize=7.15,
                color=ink,
                bbox={"fc": "white", "ec": "none", "alpha": 0.94, "pad": 0.08},
            )
title(4, 182, "C", "At 1,000 conformers per ligand")
text(464, 182, "Selected mixture in bold", 7.55, color=muted, ha="right")
text(3, 202, "Qwen:LoQI", 7.9, "bold", muted)
for x, lab in [(119, "Mean coverage"), (205, "Amprenavir"), (279, "Imatinib")]:
    text(x, 202, lab, 7.85, "bold", muted, ha="center")
text(327, 202, "Mean clusters", 7.9, "bold", muted)
rule(4, 464, 210)
recipes = [
    ("qwen", "Qwen", blue),
    ("qwen90_loqi10", "9:1", teal),
    ("qwen75_loqi25", "3:1", "#8299A9"),
    ("qwen50_loqi50", "1:1", "#8299A9"),
    ("qwen25_loqi75", "1:3", "#8299A9"),
    ("loqi", "LoQI", orange),
    ("rdkit_minimized", "RDKit min.", "#6F7782"),
]
for i, (key, label, color) in enumerate(recipes):
    row = df.loc[(key, 1000)]
    top = 218 + i * 14.4 + (3 if i == 6 else 0)
    pick = key == "qwen90_loqi10"
    if pick:
        box(3, top - 7, 462, 14, "#E3F4F0")
    if i == 6:
        rule(4, 464, top - 8.7)
    text(6, top, label, 8.2, "bold" if pick else "normal", teal if pick else ink)
    for x, field in [(119, "coverage"), (205, "Amprenavir"), (279, "Imatinib")]:
        text(
            x,
            top,
            f"{row[field]:.1%}",
            8.15,
            "bold" if pick else "normal",
            teal if pick else ink,
            ha="center",
        )
    box(327, top - 3.7, 103 * row.clusters / 300, 7.4, color)
    text(
        461,
        top,
        f"{row.clusters:.1f}",
        8.15,
        "bold" if pick else "normal",
        teal if pick else ink,
        ha="right",
    )
fig.savefig(PAPER / "figures/pharmacophore-budget.pdf", dpi=300, metadata={"CreationDate": None})
plt.close(fig)
