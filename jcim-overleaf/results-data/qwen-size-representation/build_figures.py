"""Render the Qwen size and representation figure from matched archived pools."""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

data = Path(__file__).resolve().parent
dest = data.parents[1] / "figures"
models = ["binned06", "binned17", "fsq06", "fsq17"]
ref = pd.read_csv(data / "casf-per-entry.csv")
ref = ref[(ref.cohort == "ref") & (ref.tier == "fixed")].pivot(
    index="mol_id", columns="model", values="casf_best_rmsd"
)[models]
pl = pd.read_csv(data / "plinder-per-molecule.csv")
names = pl.drop_duplicates("smiles").set_index("smiles")["name"]
pl_mat = pl.pivot(index="smiles", columns="model", values="mat_r")[models]
counts = pl.groupby("model")[["n_pb_pass", "n_generated"]].sum().loc[models]
pb = 100 * counts.n_pb_pass / counts.n_generated
assert ref.shape == (1044, 4) and pl_mat.shape == (22, 4) and names.is_unique
aggregates = [ref.mean(), pl_mat.mean(), pb]
assert all(np.isfinite(x.values).all() for x in (ref, pl_mat, pb))

assert pl.groupby("smiles").num_true_confs.nunique().eq(1).all()
assert pl.groupby("model").num_true_confs.sum().eq(1067).all()
# The original aggregate export repeated A–C with different axes in D–F.
original = pd.read_csv(data / "08-main-size-and-representation-values.csv")
for panel, series in zip("ABC", aggregates):
    rows = original[original.panel == panel].sort_values(["representation", "size"])
    np.testing.assert_allclose(series, rows.value, rtol=1e-12)

# The ligand-level comparisons use unrounded rates and equal ligand weights.
selected = ["Staurosporine", "Chloramphenicol", "Actinonin"]
pl_validity = (
    pl.assign(percent=100 * pl.n_pb_pass / pl.n_generated)
    .pivot(index="smiles", columns="model", values="percent")[models]
    .loc[pl_mat.index]
)
pmat = pl_mat.rename(index=names)
pval = pl_validity.rename(index=names)
assert np.isfinite(pval).all().all()
plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "pdf.fonttype": 42,
        "svg.fonttype": "none",
        "svg.hashsalt": "qwen-combined",
        "savefig.facecolor": "white",
        "text.color": "#142E43",
        "lines.solid_capstyle": "round",
    }
)
W, H = 540, 341
fig = plt.figure(figsize=(W / 72, H / 72))
ax = fig.add_axes([0, 0, 1, 1], xlim=(0, W), ylim=(H, 0))
ax.axis("off")
ink = "#142E43"
muted = "#435E71"
grid = "#DFE5EA"
rule = "#ABB6C0"
reps = ["Binned", "FSQ"]
colors = ["#AA589B", "#0072B2"]
highlight = "#006E68"


def txt(x, y, s, size=8, c=ink, align="left", weight="normal", white=False, **kw):
    return ax.text(
        x,
        y,
        s,
        ha=align,
        va="center",
        color=c,
        fontsize=size,
        weight=weight,
        zorder=5,
        bbox=(
            {"facecolor": "white", "edgecolor": "none", "pad": 0.45} if c in colors or white else None
        ),
        **kw,
    )


def line(x1, y1, x2, y2, c=grid, lw=0.6, z=1, **kw):
    ax.plot([x1, x2], [y1, y2], color=c, lw=lw, zorder=z, **kw)


def mark(x, y, fc, ms, ec="white", lw=0.55, marker="o", z=4):
    ax.plot(x, y, marker=marker, mfc=fc, mec=ec, mew=lw, ms=ms, linestyle="None", zorder=z)


def heading(x, y, letter, title):
    txt(x, y, letter, 10, ink, weight="bold")
    txt(x + 15, y, title, 9, ink, weight="bold")


titles = ["Mean Best RMSD (Å) ↓", "Mean MAT-R (Å) ↓", "PoseBusters pass rate ↑"]
subtitles = ["PDBbind ref · 1,044 ligands", "PLINDER-MultiRef · 22 ligands", "PLINDER-MultiRef · pooled conformers"]
ticks = [[0.32, 0.34, 0.36, 0.38], [0.38, 0.40, 0.42, 0.44], [50, 60, 70, 80, 90, 100]]
limits = [(0.308, 0.385), (0.368, 0.445), (50, 102)]


def draw_aggregate(j, values):
    x = 6 + 179 * j
    heading(x, 10, "ABC"[j], titles[j])
    txt(x + 15, 24, subtitles[j], 7.9, muted)
    xmin = x + 24
    xmax = x + 162
    ytop = 38
    ybot = 128
    mn, mx = limits[j]

    def yf(v):
        return ybot - (v - mn) * (ybot - ytop) / (mx - mn)

    for tick in ticks[j]:
        yt = yf(tick)
        line(xmin, yt, xmax, yt)
        txt(xmin - 5, yt, f"{tick:.2f}" if j < 2 else f"{tick:.0f}%", 7.1, muted, "right")
    line(xmin, ybot, xmax, ybot, rule)
    line(xmin, ytop, xmin, ybot, rule)
    x_small, x_large = xmin + 19, xmax - 43
    for xx, sz in [(x_small, "0.6B"), (x_large, "1.7B")]:
        line(xx, ybot, xx, ybot + 2.6, rule)
        txt(xx, ybot + 11, sz, 8, ink, "center")
    for k, (col, rep) in enumerate(zip(colors, reps)):
        v0, v1 = values.iloc[k * 2 : k * 2 + 2]
        y0, y1 = yf(v0), yf(v1)
        line(x_small, y0, x_large, y1, col, 1.7, 2)
        mark(x_small, y0, "white", 5.4, col, 1.35)
        mark(x_large, y1, col, 5.6, col, 0.75, "D")
        txt(x_large + 8, y1, rep, 7.8, col, weight="bold")
        offset = -10 if v0 > values.iloc[2 * (1 - k)] else 10
        for xx, yy, v in [(x_small, y0, v0), (x_large, y1, v1)]:
            txt(xx, yy + offset, f"{v:.3f}" if j < 2 else f"{v:.1f}%", 7.9, col, "center")


for j, values in enumerate(aggregates):
    draw_aggregate(j, values)


def signed(num, dec=0):
    return f"{num:+.{dec}f}".replace("-", "−") if num else "0"


def py(v):
    return 313 - (v + 16) * 125 / 122


txt(8, (py(100) + py(-10)) / 2, "PoseBusters pass rate change (pp)", 7.5, ink, "center", rotation=90)
label_offsets = [
    [(22, 1, "left"), (30, -7, "left"), (-13, -9, "right")],
    [(-5, 21, "left"), (25, 1, "left"), (20, -17, "left")],
]


def draw_ligands(j, a, b):
    dx = pmat[a] - pmat[b]
    dy = pval[b] - pval[a]
    assert dx.between(-0.225, 0.66).all() and dy.between(-16, 106).all()
    x0 = 40 + 255 * j

    def px(v):
        return x0 + (v + 0.225) * 228 / 0.885

    heading(x0 - 2, 162, "DE"[j], ["Binned → FSQ at 1.7B", "0.6B → 1.7B with FSQ"][j])
    txt(x0 + 13, 175, "PLINDER-MultiRef · 22 ligands", 7.9, muted)
    for t in [0, 25, 50, 75, 100]:
        line(px(-0.225), py(t), px(0.66), py(t), "#8E9DAA" if t == 0 else grid, 0.85 if t == 0 else 0.5)
        txt(px(-0.225) - 4, py(t), signed(t), 7.1, muted, "right")
    for t in [-0.2, 0, 0.2, 0.4, 0.6]:
        line(px(t), py(-16), px(t), py(106), "#8E9DAA" if t == 0 else grid, 0.85 if t == 0 else 0.5)
        txt(px(t), py(-16) + 8, signed(t, 1), 7.4, muted, "center")
    txt(px(0.2175), 333, "Reduction in MAT-R (Å)", 8.2, ink, "center")
    line(px(-0.225), py(106), px(-0.225), py(-16), rule)
    line(px(-0.225), py(-16), px(0.66), py(-16), rule)
    for name in dx.index:
        if name not in selected:
            ax.plot(
                px(dx[name]),
                py(dy[name]),
                marker="o",
                mfc="#758896",
                ms=4.8,
                mec="white",
                mew=0.35,
                alpha=0.8,
                zorder=3,
            )
    for name, (ux, uy, ha) in zip(selected, label_offsets[j]):
        x, y = px(dx[name]), py(dy[name])
        mark(x, y, highlight, 6.3, lw=0.75, z=6)
        xt, yt = x + ux, y + uy
        xend = xt - 3 if ha == "left" else xt + 3
        if name == selected[0] and j == 1:
            xend = xt + 5
            line(x, y, xend, yt - 6, "#45968F", 0.7, z=3)
        else:
            line(x, y, xend, yt, "#45968F", 0.7, z=3)
        txt(xt, yt, name, 7.65, ink, ha, "bold", white=True)


draw_ligands(0, "binned17", "fsq17")
draw_ligands(1, "fsq06", "fsq17")

for ext, metadata in [
    ("pdf", {"CreationDate": None, "ModDate": None}),
    ("png", None),
    ("svg", {"Date": None}),
]:
    path = dest / f"figure-qwen-size-representation.{ext}"
    fig.savefig(path, dpi=288, metadata=metadata)
    if ext == "svg":
        path.write_text("\n".join(line.rstrip() for line in path.read_text().splitlines()) + "\n")
plt.close(fig)
