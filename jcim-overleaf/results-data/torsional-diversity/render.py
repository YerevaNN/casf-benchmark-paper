"""Reproduce Figure 8 from the archived acetazolamide conformers and RMSD minima."""

import hashlib
import json
import re
import xml.etree.ElementTree as ET
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import Circle, PathPatch, Rectangle
from matplotlib.path import Path as MPath
from rdkit import Chem
from rdkit.Chem import rdDepictor
from rdkit.Chem.Draw import rdMolDraw2D

HERE = Path(__file__).resolve().parent
PAPER = HERE.parents[1]
FIG = PAPER / "figures"
inputs = [
    HERE / name
    for name in (
        "figure_arrays.npz",
        "molecule.json",
        "family_counts_and_recovery.csv",
        "reference_identities.csv",
        "render.py",
    )
]
config = json.loads((HERE / "molecule.json").read_text())
data = np.load(HERE / "figure_arrays.npz", allow_pickle=False)
methods = config["methods"]
rxy = data["reference_xy"]
rfam = data["reference_families"]
colors = config["category_colors"]
roman = ("I", "II", "III", "IV")
FAMILY_II = 1  # Zero-based family indices in the archive.
cutoff = 0.75
ink, muted, pale, rule = "#162F47", "#465F77", "#DBE5EB", "#8595A5"
blue, purple, misscolor = "#12689C", "#974483", "#A92E31"
W, H = 540, 378  # Layout coordinates in points.


def family_counts():
    """Count each conformer by its own angles and each hit by the reference's angles."""
    original = pd.read_csv(HERE / "family_counts_and_recovery.csv")
    refs = pd.read_csv(HERE / "reference_identities.csv").sort_values("cleaned_index")
    inventory = [("Experimental", np.bincount(rfam, minlength=4), None)]
    for key, method, _, _ in methods:
        rows = original[original.method == method].sort_values("orientation_group")
        counts = np.bincount(data[key + "_fam"], minlength=4)
        recovered = data[key + "_reference_minima"] <= cutoff
        hits = np.bincount(rfam[recovered], minlength=4)
        np.testing.assert_array_equal(counts, rows.n_samples)
        np.testing.assert_array_equal(hits, rows.recovered_references.astype(int))
        np.testing.assert_array_equal(inventory[0][1], rows.n_references)
        if key == "nextmol":
            assert refs.loc[~recovered, "pdb_id"].tolist() == ["8dpo"] * 4
            assert (rfam[~recovered] == FAMILY_II).all()
        inventory.append((method, counts, hits))
    return inventory


plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 8,
        "pdf.fonttype": 42,
        "svg.fonttype": "none",
        "svg.hashsalt": "azm-family",
        "axes.unicode_minus": True,
        "savefig.facecolor": "white",
    }
)


def txt(x, y, s, size=8, c=ink, b=False, align="left", **kw):
    return base.text(
        x,
        y,
        s,
        ha=align,
        va="center",
        color=c,
        fontsize=size,
        fontweight="bold" if b else "normal",
        clip_on=False,
        **kw,
    )


def line(x, y, x1, y1, c=pale, w=0.65, z=1):
    base.plot([x, x1], [y, y1], lw=w, c=c, solid_capstyle="butt", zorder=z)


def rect(x, y, w, h, c, z=0):
    base.add_patch(Rectangle((x, y), w, h, fc=c, ec="none", zorder=z))


def dot(x, y, c, s, marker="o", edge="none", lw=0.7):
    base.plot(x, y, marker=marker, ms=s, markeredgecolor=edge, mfc=c, mew=lw, zorder=5, ls="none")


def title(x, y, k, s):
    txt(x, y, k, 11, ink, True)
    txt(x + 16, y, s, 9.7, ink, True)


def structure(x, y, scale=1):
    # Render RDKit's bond and atom paths as vectors in the same axes as the labels.
    mol = Chem.MolFromSmiles(config["smiles"])
    rdDepictor.Compute2DCoords(mol)
    d = rdMolDraw2D.MolDraw2DSVG(690, 300)
    op = d.drawOptions()
    op.useBWAtomPalette()
    op.fixedFontSize = 35
    op.bondLineWidth = 3.7
    op.padding = 0.045
    d.DrawMolecule(mol)
    d.FinishDrawing()
    paths = ET.fromstring(d.GetDrawingText()).findall("{*}path")
    bonds = [mol.GetBondBetweenAtoms(*quad[1:3]).GetIdx() for quad in config["ordered_dihedral_quartets"]]
    assert bonds == [7, 3, 2]
    cmap = {bonds[0]: blue, bonds[1]: blue, bonds[2]: purple}
    for el in paths:
        attrs = el.attrib
        codes = []
        pts = []
        assert set(re.findall(r"[A-Za-z]", attrs["d"])) <= set("MLQ"), "Unsupported RDKit SVG path"
        for op, coords in re.findall(r"([MLQ])([^A-Za-z]+)", attrs["d"]):
            vertices = np.fromstring(coords.replace(",", " "), sep=" ").reshape(-1, 2) * scale / 3 + [x, y]
            pts.extend(vertices)
            codes.extend([{"M": MPath.MOVETO, "L": MPath.LINETO, "Q": MPath.CURVE3}[op]] * len(vertices))
        path = MPath(np.array(pts), codes)
        atom = attrs.get("class", "").startswith("atom")
        m = re.match("bond-(\\d+)", attrs.get("class", ""))
        idx = int(m[1]) if m else -1
        col = cmap.get(idx, ink)
        if idx in cmap:
            base.add_patch(
                PathPatch(
                    path,
                    fc="none",
                    ec="#BDE1F4" if idx != 2 else "#ECD1E4",
                    lw=6.0 * scale,
                    capstyle="round",
                    zorder=1,
                )
            )
        base.add_patch(
            PathPatch(
                path,
                fc=ink if atom else "none",
                ec="none" if atom else col,
                lw=(1.95 if idx in cmap else 1.22) * scale,
                capstyle="round",
                zorder=2,
            )
        )
    for i, (cx, cy) in enumerate([(68, 42), (149, 21), (187, 44)]):
        cx = x + scale * cx
        cy = y + scale * cy
        base.add_patch(Circle((cx, cy), 6.25, fc=[blue, blue, purple][i], ec="white", lw=0.5, zorder=3))
        txt(cx, cy + 0.1, str(i + 1), 8.3, "white", True, "center", zorder=4)


def panel_a():
    title(3, 10, "A", "Acetazolamide")
    structure(-3, 20, 0.98)
    txt(7, 131, "1, 2", 8.3, blue, True)
    txt(26, 131, "Strict rotors", 8.15)
    txt(95, 131, "3", 8.3, purple, True)
    txt(106, 131, "Amide, excluded", 8.15)


def panel_b(inventory):
    title(222, 10, "B", "Torsional families and reference recovery")
    x0, x1 = 222, 536
    midpoints = [348, 374, 400, 426]
    ytop, ygroup, yhead, ybody = 23, 33, 48, 56
    # Continuous rules and right-aligned counts, with one column per family.
    line(x0, ytop, x1, ytop, ink, 0.76)
    txt(x0, yhead, "Source", 8.05, ink, True)
    txt(329, yhead, "Total", 7.9, ink, True, "right")
    txt(387, ygroup, "Conformers by family", 7.8, ink, True, "center")
    txt(489.5, ygroup, "References recovered", 7.55, ink, True, "center")
    line(443, 40, 536, 40, rule, 0.58)
    for x, c, r in zip(midpoints, colors, roman):
        line(x - 11.6, 40, x + 11.6, 40, c, 1.85)
        txt(x, yhead, r, 8.05, ink, True, "center")
    txt(465, yhead, "Family II", 7.75, ink, True, "center")
    txt(514, yhead, "All others", 7.75, ink, True, "center")
    line(x0, ybody, x1, ybody, rule, 0.64)
    nt = inventory[0][1][FAMILY_II]
    no = inventory[0][1].sum() - nt
    rect(362.5, 56.5, 23, 74.5, "#EEF0F2")
    for j, (name, counts, nr) in enumerate(inventory):
        y = 65 + 18.9 * j
        txt(x0, y, name, 8.15, ink)
        txt(329, y, f"{sum(counts):,}", 8.15, ink, False, "right")
        for i, (x, n) in enumerate(zip(midpoints, counts)):
            txt(x + 7.6, y, str(n), 8.25, ink, i == FAMILY_II, "right")
        txt(
            465,
            y,
            "—" if nr is None else f"{nr[FAMILY_II]}/{nt}",
            8.3,
            ink,
            nr is not None and nr[FAMILY_II] < nt,
            "center",
        )
        txt(514, y, "—" if nr is None else f"{sum(nr) - nr[FAMILY_II]}/{no}", 8.3, ink, False, "center")
    line(x0, 74.1, x1, 74.1, "#B5C1CA", 0.52)
    line(x0, 132, x1, 132, ink, 0.76)


def maps(y0=153):
    w = 139
    for j, (k, method, _, hue) in enumerate(methods):
        x = 37 + 173 * j
        txt(x - 12, y0, chr(67 + j), 10.7, ink, True)
        txt(x + w / 2, y0, method, 9.25, hue, True, "center")
        ax = fig.add_axes([x / W, 1 - (y0 + 12 + w) / H, w / W, w / H])
        xy = data[k + "_xy"]
        fam = data[k + "_fam"]
        ax.set(xlim=(-0.745, 0.745), ylim=(-0.63, 0.86), xticks=[-0.5, 0, 0.5], yticks=[-0.5, 0, 0.5])
        ax.set_aspect("equal")
        for edge in ax.spines:
            ax.spines[edge].set_color("#95A8B7")
            ax.spines[edge].set_linewidth(0.64)
        ax.spines[["top", "right"]].set_visible(False)
        ax.tick_params(
            axis="both",
            labelsize=7.5,
            direction="out",
            length=2,
            pad=2,
            width=0.55,
            color="#607D90",
            labelcolor=muted,
        )
        ax.set_xticklabels(["−0.5", "0", "0.5"])
        ax.set_yticklabels(["−0.5", "0", "0.5"] if not j else [])
        if not j:
            ax.set_ylabel("MDS 2 (Å)", fontsize=8.2, labelpad=1, color=ink)
        for i, color in enumerate(colors):
            ax.scatter(*xy[fam == i].T, s=5.2, color=color, alpha=0.85, lw=0, zorder=2)
        hit = data[k + "_reference_minima"] <= cutoff
        ax.scatter(*rxy[hit].T, s=10.5, facecolor="white", edgecolor="#222A33", lw=0.55, zorder=3)
        ax.scatter(*rxy[~hit].T, marker="x", s=30, lw=2.3, color="white", zorder=4)
        ax.scatter(*rxy[~hit].T, marker="x", s=24, lw=1.23, color=misscolor, zorder=5)
        if k == "nextmol":
            top = rxy[~hit][np.argmax(rxy[~hit, 1])]
            ax.annotate(
                "PDB 8DPO (4 missed)",
                top,
                xytext=(-0.18, 0.75),
                fontsize=7.6,
                ha="center",
                color=ink,
                arrowprops={"arrowstyle": "-", "color": muted, "lw": 0.7, "shrinkA": 2, "shrinkB": 4},
            )
        if j == 1:
            ax.set_xlabel("MDS 1 (Å)", color=ink, labelpad=1.7, fontsize=8.2)


def legend(y=339):
    txt(24, y, "Torsional family", 8.3, ink, True)
    txt(365, y, "Experimental references", 8.3, ink, True)
    for i, (c, r) in enumerate(zip(colors, roman)):
        x = 27 + 164 * (i // 2)
        yy = y + 14 + 13 * (i % 2)
        dot(x, yy, c, 5.3)
        txt(x + 8, yy, r, 8, ink, True)
        theta2 = "< 90°" if i < 2 else "≥ 90°"
        theta3 = "< 90°" if i % 2 == 0 else "≥ 90°"
        txt(x + 28, yy, f"|θ₂| {theta2}", 8, ink)
        txt(x + 87, yy, f"|θ₃| {theta3}", 8, ink)
    dot(368, y + 14, "white", 4.65, "o", "#222A33", 0.68)
    txt(377, y + 14, "Recovered (RMSD ≤ 0.75 Å)", 8, ink)
    dot(368, y + 27, "none", 4.65, "x", misscolor, 1.25)
    txt(377, y + 27, "Missed (RMSD > 0.75 Å)", 8, ink)


def main():
    global fig, base
    inventory = family_counts()
    fig = plt.figure(figsize=(W / 72, H / 72), facecolor="white")
    base = fig.add_axes([0, 0, 1, 1], xlim=(0, W), ylim=(H, 0))
    base.axis("off")
    panel_a()
    panel_b(inventory)
    maps()
    legend()
    outputs = []
    for ext in ("pdf", "png", "svg"):
        path = FIG / ("figure-torsional-diversity." + ext)
        metadata = (
            {"CreationDate": None, "ModDate": None}
            if ext == "pdf"
            else {"Date": None}
            if ext == "svg"
            else None
        )
        fig.savefig(path, dpi=290, metadata=metadata)
        if ext == "svg":
            path.write_text("\n".join(line.rstrip() for line in path.read_text().splitlines()) + "\n")
        outputs.append(path)
    plt.close(fig)
    manifest = {
        "files": {
            str(path.relative_to(PAPER)): hashlib.sha256(path.read_bytes()).hexdigest() for path in outputs
        },
        "inputs": {path.name: hashlib.sha256(path.read_bytes()).hexdigest() for path in inputs},
    }
    (HERE / "rendered-files.json").write_text(json.dumps(manifest, indent=2) + "\n")


if __name__ == "__main__":
    main()
