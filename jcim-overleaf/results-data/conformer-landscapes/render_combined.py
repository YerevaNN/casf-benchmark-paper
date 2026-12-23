"""Render Figure 5 from PLINDER projections and unrounded matching distances."""

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap, Normalize, to_rgb
from matplotlib.patches import Rectangle

PAPER = Path(__file__).resolve().parents[2]
LAND = PAPER / "results-data/conformer-landscapes"
PL = PAPER / "plinder22-data"
LOQI, QWEN = "loqi_druglike", "qwen_1p7b_v2_coordtoken_step41054"
METHODS = (LOQI, QWEN)
CUTOFF = 0.75
palette = json.loads((PAPER / "sampling-data/palette.json").read_text())
orange, blue = palette["loqi_raw"][1], palette[QWEN][1]
ink, muted, rule = "#142E43", "#405568", "#BDCBD3"
diamond, neutral = "#303944", "#DFE3E6"
width, height = 468, 364  # Points at 6.5-inch text width
plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 8,
        "text.color": ink,
        "pdf.fonttype": 42,
        "savefig.facecolor": "white",
        "figure.facecolor": "white",
    }
)

# Use identical, unfiltered PLINDER pools for the maps and the comparisons.
rows = pd.read_csv(PAPER / "appendix-data/plinder-by-molecule.csv")
sets = [
    rows.loc[rows.label.eq(k)].set_index("smiles", verify_integrity=True).sort_index()
    for k in METHODS
]
loqi, qwen = sets
pd.testing.assert_frame_equal(loqi[["name", "num_true_confs"]], qwen[["name", "num_true_confs"]])
assert len(loqi) == 22
keys = {(r["method"], r["smiles"]): r["key"] for r in json.loads((PL / "entries.json").read_text())}
with np.load(PL / "nearest-distances.npz", allow_pickle=False) as original:
    for method, frame in zip(METHODS, sets):
        for s, row in frame.iterrows():
            key = keys[method, s]
            for kind, total, rate in [
                ("reference", row.num_true_confs, row.cov_r_0p75),
                ("generated", row.n_generated, row.cov_p_0p75),
            ]:
                distances = original[key + "_" + kind]
                assert len(distances) == total
                np.testing.assert_allclose((distances <= CUTOFF).mean(), rate, atol=1e-12, rtol=0)

fig = plt.figure(figsize=(width / 72, height / 72))
page = fig.add_axes([0, 0, 1, 1], xlim=(0, width), ylim=(height, 0))
page.axis("off")


def text(x, y, value, sz=8, weight="normal", color=ink, ha="left"):
    return page.text(x, y, value, fontsize=sz, fontweight=weight, color=color, va="center", ha=ha)


def line(x, y, x2, y2, stroke=rule, lw=0.55):
    page.plot([x, x2], [y, y2], lw=lw, color=stroke, solid_capstyle="butt")


def box(x, y, w, h, color):
    page.add_patch(Rectangle((x, y), w, h, color=color, lw=0))


def panel(x, y, letter, title):
    text(x, y, letter, 10.7, "bold")
    text(x + 14, y, title, 9.3, "bold")


def axes(x, y, w, h):
    return fig.add_axes([x / width, 1 - (y + h) / height, w / width, h / height])


def landscapes():
    data = json.loads((LAND / "landscape-data.json").read_text())
    meta = json.loads((LAND / "plot-data.json").read_text())
    norm = Normalize(0, 3)
    size = 120
    for j, name in enumerate(["Staurosporine", "Actinonin"]):
        m = next(m for m in data["molecules"] if m["name"] == name)
        d = m["dedup"]
        source = np.array(m["sources"])[m["pts"]["s"]]
        references = np.flatnonzero(source == "gt")[d["ref_idx"]]
        x, y = map(np.array, (d["pts"]["x"], d["pts"]["y"]))
        # Preserve Figure 5's original frame and unit aspect in each pair of maps.
        frame = np.r_[references, np.flatnonzero(np.isin(source, ["loqi", "flowr", "qwen_v2_c17"]))]
        radius = 0.575 * max(np.ptp(x[frame]), np.ptp(y[frame]))
        cx, cy = [(v[frame].min() + v[frame].max()) / 2 for v in (x, y)]
        runs = [
            r["n_clusters"] for r in meta["clusters"] if r["name"] == name and r["permutation"] > 0
        ]
        assert len(runs) == 20
        top = 9 + 163 * j
        panel(4, top, "AB"[j], name)
        text(
            253,
            top,
            f"{len(references)} references  ·  {np.mean(runs):.1f} clusters at 0.5 Å",
            7.35,
            color=muted,
            ha="right",
        )
        for i, (k, method, color) in enumerate(
            zip(("loqi", "qwen_v2_c17"), METHODS, [orange, blue])
        ):
            xx = 4 + 129 * i
            idx = np.flatnonzero(source == k)
            dist = np.array(d["nn_ref"][k])
            row = sets[i].loc[m["smiles"]]
            assert (
                len(idx) == row.n_generated == len(dist) and len(references) == row.num_true_confs
            )
            assert np.isfinite(dist).all() and np.max(dist) <= 3
            rgb = np.array(to_rgb(color))
            cmap = LinearSegmentedColormap.from_list(method, [0.2 * rgb + 0.8, rgb])
            box(xx, top + 12.5, 2.8, 8.2, color)
            text(xx + 6, top + 16.5, meta["methods"][method], 8.2, "bold")
            text(xx + size, top + 16.5, f"N = {len(idx):,}", 7.1, color=muted, ha="right")
            ax = axes(xx, top + 25, size, size)
            ax.set(
                xticks=[],
                yticks=[],
                xlim=(cx - radius, cx + radius),
                ylim=(cy - radius, cy + radius),
                aspect="equal",
            )
            for spine in ax.spines.values():
                spine.set_linewidth(0.55)
                spine.set_color(rule)
            ax.scatter(x[idx], y[idx], c=dist, norm=norm, cmap=cmap, s=3.1, linewidths=0)
            ax.scatter(
                x[references],
                y[references],
                marker="D",
                s=11,
                linewidths=0.35,
                facecolor=diamond,
                edgecolor="white",
                zorder=5,
            )
            for x_pos, metric, fraction in [
                (0.032, "COV-R", row.cov_r_0p75),
                (0.55, "COV-P", row.cov_p_0p75),
            ]:
                ax.text(
                    x_pos,
                    0.938,
                    f"{metric} {fraction:.1%}",
                    va="center",
                    fontsize=7.4,
                    transform=ax.transAxes,
                )
            if j == 1:
                bar = axes(xx + 3, 330, size - 6, 6)
                cb = fig.colorbar(
                    plt.cm.ScalarMappable(norm=norm, cmap=cmap),
                    cax=bar,
                    orientation="horizontal",
                    ticks=[0, 0.75, 1.5, 3],
                )
                cb.set_ticklabels(["0", "0.75", "1.5", "3"])
                cb.outline.set_visible(False)
                cb.ax.tick_params(labelsize=7.3, length=2, pad=1.7, colors=muted, width=0.55)
    text(128.5, 357, "RMSD to nearest reference (Å)", 8, ha="center")


def paired():
    start, end = 274, 464
    panel(start, 9, "C", "All 22 PLINDER-MultiRef ligands")
    for x, title, color in [
        (start, "LoQI higher", orange),
        (349, "Tie", neutral),
        (399, "Qwen higher", blue),
    ]:
        box(x, 25, 7.5, 7.5, color)
        text(x + 10.5, 28.75, title, 7.6, color=muted)
    for y, label, metric in [
        (54, "Reference coverage (COV-R)", "cov_r_0p75"),
        (111, "Sample precision (COV-P)", "cov_p_0p75"),
    ]:
        diffs = loqi[metric] - qwen[metric]
        counts = [(diffs > 0).sum(), (diffs == 0).sum(), (diffs < 0).sum()]
        assert sum(counts) == len(loqi)
        text(start, y, label, 8.2, "bold")
        x = start
        for count, color in zip(counts, [orange, neutral, blue]):
            w = (end - start) * count / len(loqi)
            box(x, y + 9, w - 0.4, 20, color)
            text(
                x + w / 2,
                y + 19,
                str(count),
                8.2 if count == 1 else 9,
                "bold",
                ink if color == neutral else "white",
                "center",
            )
            x += w
    panel(start, 172, "D", "Largest coverage differences")
    cols = [375, 436]
    for x, name, color in zip(cols, ["LoQI", "Qwen"], [orange, blue]):
        line(x - 23, 200, x + 23, 200, color, 1.7)
        text(x, 190, name, 8.2, "bold", ha="center")
    text(start, 190, "Ligand", 8, "bold", muted)
    examples = (loqi.cov_r_0p75 - qwen.cov_r_0p75).abs().nlargest(2).index
    for order, smiles in enumerate(examples):
        top = 211 + order * 60
        pair = [frame.loc[smiles] for frame in sets]
        text(start, top, pair[0]["name"], 8.6, "bold")
        for dy, label, metric, denom in [
            (17, "Refs. covered", "cov_r_0p75", "num_true_confs"),
            (33, "Matching samples", "cov_p_0p75", "n_generated"),
        ]:
            text(start, top + dy, label, 7.45, color=muted)
            for x, r in zip(cols, pair):
                n = r[denom]
                best = metric == "cov_r_0p75" and r[metric] == max(e[metric] for e in pair)
                text(
                    x,
                    top + dy,
                    f"{round(n * r[metric])}/{n:,}",
                    8.3,
                    "bold" if best else "normal",
                    ha="center",
                )
        if order == 0:
            line(start, top + 45, end, top + 45)
    # The symbol key and the two RMSD scales belong to the maps.
    page.scatter(start + 3, 334, marker="D", color=diamond, s=13, lw=0)
    text(start + 10, 334, "Reference structure", 7.5)
    page.scatter([368, 373], [334, 334], color=[orange, blue], s=10, lw=0)
    text(379, 334, "Generated conformer", 7.5)
    text(start, 352, "Darker dots indicate a larger RMSD.", 7.7, color=muted)


landscapes()
line(263, 2, 263, 316)
line(4, 323, 464, 323)
paired()
fig.savefig(PAPER / "figures/plinder-combined.pdf", dpi=300, metadata={"CreationDate": None})
plt.close(fig)
