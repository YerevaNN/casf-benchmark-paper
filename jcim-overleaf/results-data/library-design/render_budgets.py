"""Build the sampling-budget and library figures with the included archived inputs."""

from pathlib import Path

import matplotlib as mpl
import numpy as np
import pandas as pd

mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

HERE = Path(__file__).resolve().parent
PAPER = HERE.parents[1]
ink, muted, rule = "#142E43", "#405A6B", "#CBD9E0"
teal, zero = "#006E68", "#B43C25"
mpl.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 8,
        "text.color": ink,
        "axes.labelcolor": ink,
        "pdf.fonttype": 42,
        "xtick.color": muted,
        "ytick.color": muted,
        "savefig.facecolor": "white",
    }
)
W = 468


def canvas(height):
    fig = plt.figure(figsize=(W / 72, height / 72))
    ax = fig.add_axes([0, 0, 1, 1], xlim=(0, W), ylim=(height, 0))
    ax.axis("off")
    return fig, ax


def label(ax, x, y, s, size=8, weight="normal", color=ink, align="left"):
    ax.text(x, y, str(s), va="center", ha=align, weight=weight, fontsize=size, color=color)


def heading(ax, x, y, letter, title):
    label(ax, x, y, letter, 10.4, "bold")
    label(ax, x + 14, y, title, 9.2, "bold")


def box(ax, x, y, w, h, c):
    ax.add_patch(Rectangle((x, y), w, h, fc=c, lw=0))


def save(fig, stem):
    fig.savefig(PAPER / "figures" / f"{stem}.pdf", dpi=300, metadata={"CreationDate": None})
    plt.close(fig)


def summaries():
    raw = pd.read_csv(HERE.parent / "casf-saturation-policy/per-ligand.csv").query(
        "policy == 'qwen90_loqi10'"
    )
    assert raw.threshold_angstrom.eq(0.75).all() and raw.next_batch_attempts.eq(100).all()
    rb = "rotatable_bonds_strict"

    # Each ligand has a single ordered sequence. Evaluate the stopping rule
    # at every archived budget and exact bond count before forming display groups.
    def matrix(value):
        v = raw.pivot(index="ligand_id", columns="budget_attempts", values=value)
        assert v.shape == (1044, 25) and v.notna().all().all()
        return v

    added = matrix("new_states_in_next_batch")
    total = matrix("selected_geometric_states")
    bonds = raw.groupby("ligand_id")[rb].first()
    for k in added.columns:
        if k + 100 in total.columns:
            np.testing.assert_array_equal(total[k + 100] - total[k], added[k])
    frac = added.le(5).groupby(bonds).mean()
    sustained = frac.iloc[:, ::-1].cummin().iloc[:, ::-1].ge(0.75)
    stops = sustained.idxmax(axis=1).where(sustained.any(axis=1)).dropna().astype(int)
    assert stops.to_dict() == {0: 10, 1: 10, 2: 10, 3: 90, 4: 700}
    selected = bonds.map(stops).fillna(1000).astype(int)
    assert selected.sum() == 496230
    chosen = pd.Series([total.at[i, k] for i, k in selected.items()], index=selected.index)
    assert total[1000].gt(0).all() and chosen.le(total[1000]).all()
    assert chosen.sum() == 121260 and total[1000].sum() == 127869
    assert (added.loc[bonds.le(3), 900] == 0).sum() == 422 and added.loc[
        bonds.ge(9), 900
    ].median() == 60
    rows = []
    for k, ids in [*selected.groupby(selected).groups.items(), (None, selected.index)]:
        actual = chosen.loc[ids]
        full = total.loc[ids, 1000]
        rows.append(
            [
                k or "All",
                len(ids),
                selected.loc[ids].sum(),
                actual.sum(),
                full.sum(),
                100 * actual.sum() / full.sum(),
                100 * (actual / full).mean(),
            ]
        )
    report = pd.DataFrame(
        rows,
        columns=["budget", "ligands", "attempts", "clusters", "full_clusters", "pooled", "mean"],
    )
    return bonds, added, stops, report


def sampling():
    bonds, added, stops, report = summaries()
    fig, ax = canvas(318)
    heading(ax, 4, 9, "A", "New clusters in the next 100 attempts")
    label(ax, 464, 9, "PDBbind ref  ·  9:1 Qwen/LoQI  ·  0.75 Å", 7.65, color=muted, align="right")
    label(ax, 4, 27, "Median per ligand by number of rotatable bonds", 7.9, color=muted)
    ax.add_patch(Rectangle((305, 23.4), 10.5, 7.2, fc="none", ec=ink, lw=1.0))
    label(ax, 320, 27, "First budget meeting the stopping rule", 7.45, color=muted)
    left = 80
    dx = (464 - left) / 10
    dy = 15
    top = 51
    x = left + (np.arange(10) + 0.5) * dx
    label(ax, 4, 43, "Prior attempts", 7.8, "bold", muted)
    for c, xc in enumerate(x):
        label(ax, xc, 43, str(c) if c < 9 else "≥9", 8.4, "bold", ink, "center")
    displayed = [10, 90, 200, 500, 700, 900]
    groups = bonds.clip(upper=9)
    med = added.groupby(groups).median().T
    # The printed cell values are medians. Borders are computed separately from the full distributions.
    cmap = mpl.colors.LinearSegmentedColormap.from_list(
        "new_clusters",
        [
            (0, "#F1F6F7"),
            (0.22, "#B0DEDB"),
            (0.49, "#66BBB6"),
            (0.565, "#167A75"),
            (0.81, "#00655F"),
            (1, "#004641"),
        ],
    )
    for j, k in enumerate(displayed):
        yy = top + j * dy
        label(
            ax,
            65,
            yy + dy / 2,
            f"{k:,}",
            8.1,
            "bold" if k in (10, 90, 700) else "normal",
            ink,
            "right",
        )
        for c, xc in enumerate(x):
            value = med.at[k, c]
            color = cmap(float(value / 90))
            box(ax, xc - dx / 2 + 0.45, yy + 0.45, dx - 0.9, dy - 0.9, color)
            if stops.get(c) == k:
                ax.add_patch(
                    Rectangle((xc - dx / 2 + 1, yy + 1), dx - 2, dy - 2, ec=ink, fc="none", lw=1.1)
                )
            label(
                ax,
                xc,
                yy + dy / 2,
                f"{value:g}",
                8,
                "normal",
                "white" if value >= 48 else ink,
                "center",
            )
    label(ax, 4, 153, "No new clusters", 7.65, "bold")
    label(ax, 4, 164, "Attempts 901–1,000", 7.05, color=muted)
    for c, xc in enumerate(x):
        last = added.loc[groups.eq(c), 900]
        label(ax, xc, 158, f"{last.eq(0).sum()}/{len(last)}", 7.6, color=muted, align="center")
    ax.hlines(174, 4, 464, color=rule, lw=0.7)
    heading(ax, 4, 188, "B", "Selected sampling budgets")
    heading(ax, 239, 188, "C", "Clusters retained vs. 1,000 attempts")
    for px, title in [(19, "Bonds"), (62, "Ligands"), (115, "Attempts"), (188, "Qwen + LoQI")]:
        label(ax, px, 207, title, 7.7, "bold", muted, "center")
    for px, title in [(291, "Pooled"), (406, "Mean per ligand")]:
        label(ax, px, 207, title, 7.7, "bold", muted, "center")
    ax.vlines(228, 181, 313, color=rule, lw=0.55)
    ax.hlines(216, 4, 464, color=rule, lw=0.55)
    for i, (rb, row) in enumerate(zip(["0–2", "3", "4", "≥5", "All"], report.itertuples())):
        y = 225 + i * 16.8 + (2 if i == 4 else 0)
        if i == 4:
            box(ax, 4, y - 9, 460, 18, "#E4F3F1")
        if i in (0, 2):
            box(ax, 4, y - 8, 219, 16, "#F3F7F9")
        label(ax, 19, y, rb, 8.2, "bold", ink, "center")
        label(ax, 62, y, f"{row.ligands:,}", 8.1, "normal", ink, "center")
        if i < 4:
            k = int(row.budget)
            label(ax, 115, y, f"{k:,}" + ("*" if i == 3 else ""), 8.4, "bold", ink, "center")
            label(ax, 188, y, f"{9 * k // 10} + {k // 10}", 8, align="center")
        else:
            savings = 1 - row.attempts / (row.ligands * 1000)
            label(
                ax,
                155,
                y,
                f"{row.attempts:,} attempts  (−{savings:.1%})",
                7.5,
                "bold",
                teal,
                "center",
            )
        for x0, pct in [(241, row.pooled), (355, row.mean)]:
            box(ax, x0, y - 3.9, 67, 7.8, "#E5EBEF" if i < 4 else "#CDDFDE")
            box(ax, x0, y - 3.9, 67 * pct / 100, 7.8, teal)
            label(
                ax,
                x0 + 102,
                y,
                f"{pct:.1f}%",
                8.0,
                "bold" if i == 4 else "normal",
                teal if i == 4 else ink,
                "right",
            )
    label(
        ax,
        4,
        311,
        "* The 1,000-attempt cap applies when the stopping rule is unmet.",
        7.55,
        color=muted,
    )
    save(fig, "figure-7-sampling")


def library():
    # Reproduce the original ChEMBL34 data, grouping, seeded jitter, and log1p axis.
    d = pd.read_csv(HERE / "data/figure-7.csv", dtype={"bin": str})
    d["attempts"] = d.q_attempts + d.l_attempts
    assert d.groupby(["bin", "size_block"]).size().eq(20).all()
    groups = ["0-2", "3", "4", "5-6", "7-8", "9+"]
    assert len(d) == d.ligand_id.nunique() == 600
    assert d.groupby("bin").size().eq(100).all()
    assert d.groupby("bin").attempts.first().reindex(groups).tolist() == [
        11,
        110,
        880,
        1100,
        1100,
        1100,
    ]
    fig, page = canvas(191)
    label(page, 4, 9, "ChEMBL34 clusters after structural validation", 9.5, "bold")
    label(page, 464, 9, "100 structures per group", 7.9, color=muted, align="right")
    ax = fig.add_axes([44 / W, 33 / 191, 418 / W, 119 / 191])
    ax.set_xlim(-0.5, 5.5)
    ax.set_ylim(-0.27, np.log1p(1530))
    ticks = [0, 1, 3, 10, 30, 100, 300, 1000]
    ax.set_yticks(np.log1p(ticks), [f"{x:,}" for x in ticks])
    ax.set_ylabel("Clusters at 0.5 Å", fontsize=8.1)
    ax.set_xticks(range(6), ["0–2", "3", "4", "5–6", "7–8", "≥9"])
    ax.set_xlabel("Strict rotatable bonds", fontsize=8.1, labelpad=4)
    ax.tick_params(length=0, labelsize=7.7, pad=4)
    ax.axvspan(2.5, 5.5, fc="#ECF3F6", ec="none", zorder=0)
    ax.set_axisbelow(True)
    for edge, sp in ax.spines.items():
        sp.set_visible(edge in ("left", "bottom"))
        sp.set_color("#9AAFB8")
        sp.set_linewidth(0.6)
    ax.grid(axis="y", lw=0.55, color=rule)
    label(page, 41, 28, "Median", 7.65, color=muted, align="right")
    rng = np.random.default_rng(7353)
    for j, group in enumerate(groups):
        y = d.loc[d.bin == group, "passing_clusters"].to_numpy()
        jitter = rng.uniform(-0.24, 0.24, len(y))
        ax.scatter(j + jitter, np.log1p(y), s=6.4, color=teal, edgecolors="none", alpha=0.39)
        ax.scatter(
            j + jitter[y == 0],
            np.zeros((y == 0).sum()),
            s=10.8,
            color=zero,
            edgecolors="white",
            lw=0.3,
            zorder=3,
        )
        q1, med, q3 = np.log1p(np.percentile(y, [25, 50, 75]))
        ax.plot([j, j], [q1, q3], color=ink, lw=2.4, solid_capstyle="round")
        ax.plot([j - 0.13, j + 0.13], [med, med], color="white", lw=3.6)
        ax.plot([j - 0.13, j + 0.13], [med, med], color=ink, lw=1.8)
        label(page, 44 + (j + 0.5) * 418 / 6, 28, f"{np.median(y):g}", 8.3, "bold", teal, "center")
    save(fig, "supporting/production-clusters")


if __name__ == "__main__":
    sampling()
    library()
