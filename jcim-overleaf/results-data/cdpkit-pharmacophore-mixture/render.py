#!/usr/bin/env python3
"""Render the PLINDER-22 pharmacophore allocation figures and tables."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
from matplotlib.ticker import NullLocator
import numpy as np
import pandas as pd


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
FIGURE_BASENAME = ROOT / "figures" / "figure-pharmacophore-mixture"
SUPPORTING = ROOT / "figures" / "supporting"

REFERENCE_CONDITION = "6/6"
REFERENCE_RADIUS = 0.5
FAMILIES = [
    "individual_ligand",
    "shared_ligand",
    "individual_interaction",
    "shared_protein",
]
ALL_RECIPES = [
    "qwen",
    "qwen90_loqi10",
    "qwen75_loqi25",
    "qwen50_loqi50",
    "qwen25_loqi75",
    "loqi",
    "rdkit_raw",
    "rdkit_minimized",
]
MAIN_RECIPES = [
    "qwen",
    "loqi",
    "qwen90_loqi10",
    "qwen75_loqi25",
    "qwen50_loqi50",
    "rdkit_minimized",
]
LABELS = {
    "qwen": "Qwen",
    "loqi": "LoQI",
    "qwen90_loqi10": "Qwen 90 / LoQI 10",
    "qwen75_loqi25": "Qwen 75 / LoQI 25",
    "qwen50_loqi50": "Qwen 50 / LoQI 50",
    "qwen25_loqi75": "Qwen 25 / LoQI 75",
    "rdkit_raw": "RDKit raw",
    "rdkit_minimized": "RDKit minimized",
}
LATEX_LABELS = {
    "qwen": "Qwen",
    "loqi": "LoQI",
    "qwen90_loqi10": "Qwen/LoQI 90:10",
    "qwen75_loqi25": "Qwen/LoQI 75:25",
    "qwen50_loqi50": "Qwen/LoQI 50:50",
    "qwen25_loqi75": "Qwen/LoQI 25:75",
    "rdkit_raw": "RDKit raw",
    "rdkit_minimized": "RDKit minimized",
}
FAMILY_LABELS = {
    "individual_ligand": "Individual ligand",
    "shared_ligand": "Shared ligand",
    "individual_interaction": "Individual interaction",
    "shared_protein": "Shared protein",
}
PALETTE = json.loads((ROOT / "sampling-data/palette.json").read_text())
COLORS = {
    "qwen": PALETTE["qwen_1p7b_v2_coordtoken_step41054"][1],
    "loqi": PALETTE["loqi_raw"][1],
    "qwen90_loqi10": "#006E68",
    "qwen75_loqi25": "#9B6C9E",
    "qwen50_loqi50": "#603994",
    "qwen25_loqi75": "#CC79A7",
    "rdkit_raw": PALETTE["rdkit_random_raw"][1],
    "rdkit_minimized": PALETTE["rdkit_random_minimized"][1],
}
MARKERS = {
    "qwen": "o",
    "loqi": "s",
    "qwen90_loqi10": "X",
    "qwen75_loqi25": "P",
    "qwen50_loqi50": "D",
    "qwen25_loqi75": "h",
    "rdkit_raw": "^",
    "rdkit_minimized": "v",
}
LINESTYLES = {
    "qwen": "-",
    "loqi": "-",
    "qwen90_loqi10": "-",
    "qwen75_loqi25": "-",
    "qwen50_loqi50": "-",
    "qwen25_loqi75": "-.",
    "rdkit_raw": "--",
    "rdkit_minimized": ":",
}


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def reference_coverage(frame: pd.DataFrame) -> pd.DataFrame:
    return frame[
        (frame["condition"] == REFERENCE_CONDITION)
        & np.isclose(frame["radius_angstrom"], REFERENCE_RADIUS)
    ].copy()


def style_axis(axis: plt.Axes) -> None:
    axis.grid(color="#E3E8EC", linewidth=0.65)
    axis.set_axisbelow(True)
    axis.spines[["top", "right"]].set_visible(False)
    axis.set_xscale("log")
    axis.set_xlim(17, 1180)
    axis.set_xticks([20, 100, 500, 1000])
    axis.set_xticklabels(["20", "100", "500", "1,000"])
    axis.set_xlabel("Cached-conformer budget")


def plot_coverage(
    axis: plt.Axes,
    frame: pd.DataFrame,
    family: str,
    recipes: list[str],
    *,
    title: str,
) -> None:
    subset = frame[frame["family"] == family]
    for recipe in recipes:
        curve = subset[subset["recipe"] == recipe].sort_values("budget")
        if len(curve) != 4:
            raise ValueError(f"Expected four budgets for {family}/{recipe}")
        axis.plot(
            curve["budget"],
            100 * curve["coverage"],
            color=COLORS[recipe],
            marker=MARKERS[recipe],
            linestyle=LINESTYLES[recipe],
            markersize=4.3,
            linewidth=1.8,
            alpha=0.96,
        )
    axis.set_ylim(18, 101)
    axis.set_yticks([20, 40, 60, 80, 100])
    axis.set_ylabel("Expected query coverage (%)")
    axis.set_title(title, loc="left", pad=8, fontweight="bold")
    style_axis(axis)


def paired_contrast(
    paired: pd.DataFrame,
    family: str,
    budget: int,
    left: str,
    right: str,
) -> tuple[float, float, float]:
    rows = paired[
        (paired["family"] == family)
        & (paired["budget"] == budget)
        & (
            ((paired["left"] == left) & (paired["right"] == right))
            | ((paired["left"] == right) & (paired["right"] == left))
        )
    ]
    if len(rows) != 1:
        raise ValueError(f"Expected one contrast for {family}/{budget}/{left}/{right}")
    row = rows.iloc[0]
    if row["left"] == left:
        values = row["difference"], row["ci_low"], row["ci_high"]
    else:
        values = -row["difference"], -row["ci_high"], -row["ci_low"]
    return tuple(100 * float(value) for value in values)


def format_contrast(values: tuple[float, float, float]) -> str:
    difference, low, high = values
    text = f"{difference:+.2f} [{low:.2f}, {high:.2f}]"
    if low > 0 or high < 0:
        return f"\\textbf{{{text}}}"
    return text


def build_main_table(coverage: pd.DataFrame, diversity: pd.DataFrame) -> None:
    reference = reference_coverage(coverage)
    shared = reference[reference["family"] == "shared_ligand"].pivot(
        index="recipe", columns="budget", values="coverage"
    )
    endpoint_diversity = diversity[
        (diversity["budget"] == 1000)
        & np.isclose(diversity["cluster_radius"], REFERENCE_RADIUS)
    ].set_index("recipe")["clusters"]
    rows = []
    for index, recipe in enumerate(MAIN_RECIPES):
        shade = "\\rowcolor{tableShade}\n" if index % 2 == 0 else ""
        rows.append(
            f"{shade}{LATEX_LABELS[recipe]} & {100 * shared.loc[recipe, 20]:.2f} & "
            f"{100 * shared.loc[recipe, 1000]:.2f} & {endpoint_diversity.loc[recipe]:.2f} \\\\"
        )
    content = r"""% Rebuild with results-data/cdpkit-pharmacophore-mixture/render.py.
\begin{table*}[htbp]
\centering\footnotesize
\setlength{\tabcolsep}{7pt}
\renewcommand{\arraystretch}{1.20}
\caption{Primary shared-ligand coverage and geometric breadth at small and large cached-conformer budgets.}
\label{tab:pharmacophore-mixture}
\begin{tabular*}{\linewidth}{@{\extracolsep{\fill}}lrrr@{}}
\toprule
\textbf{Allocation} & \textbf{Coverage at 20 (\%)} & \textbf{Coverage at 1,000 (\%)} & \textbf{Clusters at 1,000} \\
\midrule
""" + "\n".join(rows) + r"""
\bottomrule
\end{tabular*}
\par\smallskip
\begin{minipage}{\linewidth}
Coverage is the expected percentage of shared-ligand queries satisfied under the six-of-six, 0.5~\AA{} condition and is averaged equally across 19 eligible molecules. Clusters are molecule-averaged greedy clusters of valid conformers at a 0.5~\AA{} symmetry-aware heavy-atom RMSD threshold across all 22 molecules. RDKit minimized is the stronger RDKit control for shared-ligand coverage at every displayed budget. Full allocation results and molecule-bootstrap intervals are reported in the Supporting Information.
\end{minipage}
\end{table*}
"""
    (ROOT / "tables" / "pharmacophore-mixture.tex").write_text(content)


def build_supporting_tables(
    coverage: pd.DataFrame,
    paired: pd.DataFrame,
    scope: pd.DataFrame,
    diversity: pd.DataFrame,
    validity: pd.DataFrame,
) -> None:
    reference = reference_coverage(coverage)
    stringent = reference[["family", "queries", "parents", "molecules"]].drop_duplicates()
    stringent = stringent.set_index("family", verify_integrity=True)
    scope_index = scope.set_index("family")
    scope_rows = []
    family_heads = []
    for family in FAMILIES:
        row, subset = scope_index.loc[family], stringent.loc[family]
        scope_rows.append(
            f"{FAMILY_LABELS[family]} & {row.queries:,} & {row.parents:,} & {row.molecules_with_queries} & "
            f"{subset.queries:,} & {subset.parents:,} & {subset.molecules}" + r" \\"
        )
        words = FAMILY_LABELS[family].replace("Individual", "Ind.").replace(" ", r"\\")
        family_heads.append(r"\shortstack{" + words + r"\\$n=" + str(subset.molecules) + r"$}")

    k1000 = reference[reference["budget"] == 1000].pivot(
        index="recipe", columns="family", values="coverage"
    )
    endpoint_diversity = diversity[
        (diversity["budget"] == 1000)
        & np.isclose(diversity["cluster_radius"], REFERENCE_RADIUS)
    ].set_index("recipe")
    endpoint_rows = []
    for recipe in ALL_RECIPES:
        values = " & ".join(
            f"{100 * k1000.loc[recipe, family]:.2f}" for family in FAMILIES
        )
        endpoint_rows.append(
            f"{LATEX_LABELS[recipe]} & {values} & "
            f"{endpoint_diversity.loc[recipe, 'clusters']:.2f} & "
            f"{endpoint_diversity.loc[recipe, 'effective_clusters']:.2f} \\\\"
        )

    validity_rows = []
    validity_index = validity.set_index("method")
    for recipe in ["qwen", "loqi", "rdkit_raw", "rdkit_minimized"]:
        row = validity_index.loc[recipe]
        percent = 100 * row.valid_for_coverage / row.supplied
        shown = r"$>99.99$" if 99.99 < percent < 100 else f"{percent:.2f}"
        validity_rows.append(
            f"{LATEX_LABELS[recipe]} & {int(row['supplied']):,} & "
            f"{int(row['pb_pass']):,} & {int(row['coordinate_identity_pass']):,} & "
            f"{int(row['valid_for_coverage']):,} & "
            f"{shown} \\\\"
        )

    contrast_specs = [
        (20, "LoQI minus Qwen", "loqi", "qwen"),
        (1000, "Qwen minus LoQI", "qwen", "loqi"),
        (1000, "90:10 minus Qwen", "qwen90_loqi10", "qwen"),
        (1000, "75:25 minus Qwen", "qwen75_loqi25", "qwen"),
        (1000, "50:50 minus Qwen", "qwen50_loqi50", "qwen"),
        (1000, "50:50 minus 75:25", "qwen50_loqi50", "qwen75_loqi25"),
        (1000, "90:10 minus 75:25", "qwen90_loqi10", "qwen75_loqi25"),
        (1000, "90:10 minus 50:50", "qwen90_loqi10", "qwen50_loqi50"),
        (1000, "50:50 minus RDKit minimized", "qwen50_loqi50", "rdkit_minimized"),
    ]
    contrast_rows = [
        f"{budget:,} & {label} & "
        f"{format_contrast(paired_contrast(paired, 'shared_ligand', budget, left, right))} \\\\"
        for budget, label, left, right in contrast_specs
    ]

    contrast_rows.insert(8, r"\addlinespace[3pt]")
    contrast_rows.insert(5, r"\addlinespace[3pt]")

    content = r"""% Rebuild with results-data/cdpkit-pharmacophore-mixture/render.py.
\begin{table}[htbp]
\centering\footnotesize
\renewcommand{\arraystretch}{1.14}
\caption{Pharmacophore queries, parent hypotheses and eligible ligands.}
\label{tab:cdpkit-query-scope}
\setlength{\tabcolsep}{2pt}
\begin{tabular*}{\linewidth}{@{\extracolsep{\fill}}lrrr@{\hspace{8pt}}rrr@{}}
\toprule
& \multicolumn{3}{c}{\textbf{All conditions}} & \multicolumn{3}{c}{\textbf{Six of six at 0.5~\AA{}}} \\
\cmidrule(lr){2-4}\cmidrule(l){5-7}
Family & Records & Parents built & Ligands & Queries & Parents used & Ligands \\
\midrule
""" + "\n".join(scope_rows) + r"""
\bottomrule
\end{tabular*}
\par\smallskip
\begin{minipage}{\linewidth}\footnotesize
Each query variant contributes one record at each of three tolerances
(0.5, 0.75, and 1.0~\AA{}). The left columns include the three-pose
sensitivity analyses and all parent hypotheses constructed, including those
that yielded no eligible query. The right columns count eligible queries
and their parents in the primary analysis at a single tolerance.
Ligand counts include only ligands with an eligible query in the indicated
family and condition.
\end{minipage}
\end{table}

\begin{table*}[htbp]
\centering\footnotesize
\renewcommand{\arraystretch}{1.14}
\setlength{\tabcolsep}{3.2pt}
\caption{Expected stringent pharmacophore-query coverage and geometric breadth at budget 1,000.}
\label{tab:cdpkit-endpoint-coverage}
\begin{tabular*}{\linewidth}{@{\extracolsep{\fill}}lrrrrrr@{}}
\toprule
Allocation & """ + " & ".join(family_heads) + r""" & Clusters & \shortstack{Effective\\clusters} \\
\midrule
""" + "\n".join(endpoint_rows) + r"""
\bottomrule
\end{tabular*}
\par\smallskip
\begin{minipage}{\linewidth}\footnotesize
Coverage is a percentage over $n$ eligible ligands for six of six features at 0.5~\AA{}. Mean greedy and exponential-Shannon effective cluster counts use a 0.5~\AA{} RMSD threshold and average 20 reproducible draws across 22 molecules. Qwen is listed first in mixed allocations. Coverage averages subsets within a parent, parents within a molecule, and then molecules equally.
\end{minipage}
\end{table*}

\begin{table}[htbp]
\centering\footnotesize
\renewcommand{\arraystretch}{1.14}
\caption{Candidate validity accounting for the pharmacophore allocation experiment.}
\label{tab:cdpkit-validity}
\begin{tabular*}{\linewidth}{@{\extracolsep{\fill}}lrrrrr@{}}
\toprule
\textbf{Source} & \textbf{Cached} & \textbf{PB pass} & \textbf{Coordinate identity pass} & \textbf{Final valid} & \textbf{Valid (\%)} \\
\midrule
""" + "\n".join(validity_rows) + r"""
\bottomrule
\end{tabular*}
\par\smallskip
\begin{minipage}{\linewidth}\footnotesize
Each of the 22 ligands contributed 1,000 cached conformers per source.
A completion pass added 53 accepted conformers to the 21,947 Qwen conformers
in Table~\ref{tab:plinder-secondary}. A final valid conformer passes PoseBusters, stored-graph identity, and coordinate-derived identity checks. Rejected entries consume cached-conformer budget and are not replaced.
\end{minipage}
\end{table}

\begin{table}[htbp]
\centering\footnotesize
\renewcommand{\arraystretch}{1.14}
\caption{Paired shared-ligand coverage contrasts under the stringent query condition.}
\label{tab:cdpkit-shared-contrasts}
\begin{tabular*}{\linewidth}{@{\extracolsep{\fill}}llr@{}}
\toprule
\textbf{Budget} & \textbf{Contrast} & \textbf{Difference (pp [95\% interval])} \\
\midrule
""" + "\n".join(contrast_rows) + r"""
\bottomrule
\end{tabular*}
\par\smallskip
\begin{minipage}{\linewidth}\footnotesize
Differences use six-of-six queries at 0.5~\AA{} and resample the 19 eligible molecules. Bold intervals exclude zero. Intervals are exploratory and are not adjusted for the full query grid.
\end{minipage}
\end{table}
"""
    (ROOT / "tables" / "supporting-pharmacophore-mixture.tex").write_text(content)


def save_figure(figure: plt.Figure, basename: Path) -> list[Path]:
    basename.parent.mkdir(parents=True, exist_ok=True)
    outputs = []
    metadata = {
        "png": {"Software": "matplotlib PLINDER-22 pharmacophore renderer"},
        "pdf": {
            "Creator": "matplotlib PLINDER-22 pharmacophore renderer",
            "CreationDate": None,
            "ModDate": None,
        },
        "svg": {"Date": None},
    }
    for extension in ("png", "pdf", "svg"):
        destination = basename.with_suffix(f".{extension}")
        figure.savefig(destination, dpi=300, metadata=metadata[extension])
        outputs.append(destination)
    svg = basename.with_suffix(".svg")
    svg.write_text("\n".join(line.rstrip() for line in svg.read_text().splitlines()) + "\n")
    return outputs


def render_main_figure(reference: pd.DataFrame, diversity: pd.DataFrame) -> list[Path]:
    shared = reference[reference.family == "shared_ligand"]
    endpoint = diversity[
        (diversity.budget == 1000) & np.isclose(diversity.cluster_radius, REFERENCE_RADIUS)
    ]
    assert shared.molecules.eq(19).all() and shared.queries.eq(601).all()
    assert endpoint.molecules.eq(22).all()
    coverage = shared.pivot(index="recipe", columns="budget", values="coverage") * 100
    clusters = endpoint.set_index("recipe")["clusters"]
    styles = [
        ("qwen", "Qwen", COLORS["qwen"], "o", "-"),
        ("qwen90_loqi10", "90:10", COLORS["qwen90_loqi10"], "D", "-"),
        ("qwen75_loqi25", "75:25", COLORS["qwen75_loqi25"], "^", (0, (4, 2))),
        ("qwen50_loqi50", "50:50", COLORS["qwen50_loqi50"], "v", (0, (2, 1.7))),
        ("loqi", "LoQI", COLORS["loqi"], "s", "-"),
        ("rdkit_minimized", "RDKit min.", COLORS["rdkit_minimized"], "P", (0, (3, 2))),
    ]
    assert {row[0] for row in styles} == set(MAIN_RECIPES)
    ink, muted = "#142E43", "#435E71"
    figure = plt.figure(figsize=(6.5, 2.65))
    axis = figure.add_axes([.088, .209, .355, .615])
    summary = figure.add_axes([.495, .17, .495, .692])
    figure.text(.021, .925, "A   Shared-ligand coverage", fontsize=9.1, weight="bold", color=ink)
    figure.text(.495, .925, "B   At 1,000 cached conformers", fontsize=9.1, weight="bold", color=ink)
    axis.set_xscale("log")
    axis.set_xlim(17, 1210)
    axis.set_ylim(40, 100)
    axis.set_xticks([20, 100, 500, 1000], ["20", "100", "500", "1,000"])
    axis.xaxis.set_minor_locator(NullLocator())
    axis.set_yticks(np.arange(40, 101, 10))
    axis.set_axisbelow(True)
    axis.grid(axis="y", lw=.65, color="#E1E7EB")
    axis.tick_params(length=0, pad=4, labelsize=7.6, colors=muted)
    axis.spines[["left", "top", "right"]].set_visible(False)
    axis.spines["bottom"].set(color="#C9D6DF", linewidth=.8)
    axis.set_xlabel("Cached conformers per ligand", labelpad=5, fontsize=8.2, color=ink)
    axis.set_ylabel("Expected query coverage (%)", labelpad=3, fontsize=8.2, color=ink)

    # The endpoint rows also key the curves in panel A.
    summary.set_axis_off()
    summary.set_xlim(0, 100)
    summary.set_ylim(6.67, -.78)
    for x, label in [(.5, "Qwen:LoQI"), (42, "Coverage"), (77, "Mean clusters")]:
        summary.text(x, -.39, label, fontsize=7.2, color=muted, weight="bold",
                     ha="left" if x < 1 else "center", va="center")
    for pos in (.09, 5.13):
        summary.axhline(pos, color="#C8D3DC", lw=.7)
    bar_start = 54.25
    for i, (recipe, label, color, marker, line) in enumerate(styles):
        selected = recipe == "qwen90_loqi10"
        weight = "bold" if selected else "normal"
        style = dict(color=color, linestyle=line, marker=marker,
                     markersize=4.4 if selected else 4.0, markeredgecolor="white",
                     markeredgewidth=.42, linewidth=1.85 if selected else 1.35,
                     zorder=5 if selected else 4 if recipe in ("qwen", "loqi") else 3)
        axis.plot(coverage.columns, coverage.loc[recipe], **style)
        y = .59 + i + (.17 if recipe == "rdkit_minimized" else 0)
        if selected:
            summary.add_patch(Rectangle((0, y - .49), 100, .98, fc="#E4F4F1", ec="none"))
        summary.plot([1.3, 5.5, 9.7], [y, y, y], markevery=[1], **style)
        text_style = dict(color=color if selected else ink, weight=weight, va="center")
        summary.text(12, y, label, fontsize=7.9, ha="left", **text_style)
        summary.text(42, y, f"{coverage.loc[recipe, 1000]:.2f}%", fontsize=7.85,
                     ha="center", **text_style)
        count = clusters.loc[recipe]
        summary.barh(y, count / 280 * 32.6, height=.43, left=bar_start, color=color, ec="none")
        summary.text(99.1, y, f"{count:.1f}", fontsize=7.8, ha="right", **text_style)
    summary.plot([bar_start, bar_start], [.31, 6.06], color="#C8D3DC", lw=.5)
    figure.text(.497, .083, "Coverage across 19 ligands · Clusters across 22",
                fontsize=6.9, color=muted)
    outputs = save_figure(figure, FIGURE_BASENAME)
    plt.close(figure)
    return outputs


def render_supporting_coverage(reference: pd.DataFrame) -> list[Path]:
    figure, axes = plt.subplots(2, 2, figsize=(8.5, 5.6), sharex=True, sharey=True)
    for index, (axis, family) in enumerate(zip(axes.flat, FAMILIES)):
        qualifier = "ligand-only" if family in {"individual_ligand", "shared_ligand"} else "protein-informed"
        plot_coverage(
            axis,
            reference,
            family,
            ALL_RECIPES,
            title=f"{chr(65 + index)}   {FAMILY_LABELS[family]}",
        )
        if index % 2:
            axis.set_ylabel("")
    handles = [
        Line2D(
            [],
            [],
            color=COLORS[recipe],
            marker=MARKERS[recipe],
            linestyle=LINESTYLES[recipe],
            markersize=4.2,
            linewidth=1.6,
            label=LABELS[recipe],
        )
        for recipe in ALL_RECIPES
    ]
    figure.legend(
        handles=handles,
        loc="upper center",
        ncol=4,
        frameon=False,
        fontsize=7.8,
        bbox_to_anchor=(0.5, 1.01),
    )
    figure.subplots_adjust(left=0.09, right=0.985, bottom=0.09, top=0.84, hspace=0.40, wspace=0.16)
    outputs = save_figure(figure, SUPPORTING / "cdpkit-all-family-coverage")
    plt.close(figure)
    return outputs


def render_supporting_grid(coverage: pd.DataFrame) -> list[Path]:
    """Redraw the archived 1,000-conformer grid without changing its values."""
    selected = coverage[coverage.budget.eq(1000) & coverage.recipe.isin(["qwen", "loqi"])]
    conditions = ["3/3", "4/4", "4/5", "5/5", "5/6", "6/6", "full"]
    radii = [0.5, 0.75, 1.0]
    families = ["individual_ligand", "individual_interaction", "shared_ligand", "shared_protein"]
    figure, axes = plt.subplots(2, 4, figsize=(7.6, 4.8))
    figure.subplots_adjust(left=.075, right=.90, top=.85, bottom=.10, wspace=.28, hspace=.61)
    specs = [("coverage", "A   Query coverage", .96),
             ("gated_match_fraction", "B   Valid matching conformers / cached conformers", .451)]
    # Negative differences favor LoQI, positive ones favor Qwen.
    contrast = LinearSegmentedColormap.from_list(
        "coverage_difference",
        ["#8C3614", COLORS["loqi"], "#FDFDFD", COLORS["qwen"], "#093C65"],
    )
    for row, (metric, title, title_y) in enumerate(specs):
        paired = selected.pivot(index=["family", "condition", "radius_angstrom"],
                                columns="recipe", values=metric)
        differences = 100 * (paired.qwen - paired.loqi)
        assert len(differences) == 84 and np.isfinite(differences).all()
        limit = max(1., float(differences.abs().max()))
        figure.text(.075, title_y, title, fontsize=9.5, weight="bold")
        for col, family in enumerate(families):
            axis = axes[row, col]
            values = differences.loc[family].unstack("radius_angstrom").loc[conditions, radii]
            image = axis.imshow(values, aspect="auto", cmap=contrast, vmin=-limit, vmax=limit)
            axis.set_xticks(range(3), ["0.5", "0.75", "1.0"], fontsize=7.2)
            axis.set_yticks(range(7), conditions, fontsize=7.2)
            axis.tick_params(length=0, pad=3)
            axis.set_xlabel("Tolerance (Å)", fontsize=7.2, labelpad=2)
            if col == 0:
                axis.set_ylabel("Feature requirement", fontsize=7.2, labelpad=3)
            if row == 0:
                axis.set_title(FAMILY_LABELS[family].replace(" ", "\n", 1), fontsize=8, pad=6)
            for y, x in np.ndindex(values.shape):
                value = values.iloc[y, x]
                axis.text(x, y, f"{value:+.1f}", ha="center", va="center", fontsize=7.2,
                          color="white" if abs(value) > .43 * limit else "#142E43")
        position = axes[row, -1].get_position()
        cax = figure.add_axes([.925, position.y0, .013, position.height])
        colorbar = figure.colorbar(image, cax=cax)
        colorbar.ax.tick_params(labelsize=7, length=2, pad=2)
        colorbar.set_label("Qwen − LoQI (pp)", fontsize=7.2, labelpad=3)
    outputs = save_figure(figure, SUPPORTING / "cdpkit-generator-separation-grid")
    plt.close(figure)
    return outputs


def render_query_examples() -> list[Path]:
    """Keep the original four examples and views, using a shared feature legend."""
    from matplotlib.ticker import MaxNLocator

    examples = json.loads((HERE / "query-example-geometries.json").read_text())["examples"]
    figure = plt.figure(figsize=(8, 5.8))
    figure.subplots_adjust(left=.01, right=.96, bottom=.12, top=.94, hspace=.35, wspace=.06)
    palette = plt.get_cmap("tab10")
    colors = {}
    labels = {"AROMATIC": "Aromatic", "H_BOND_ACCEPTOR": "H-bond acceptor",
              "HALOGEN_BOND_DONOR": "Halogen-bond donor", "HYDROPHOBIC": "Hydrophobic",
              "H_BOND_DONOR": "H-bond donor"}
    for i, example in enumerate(examples):
        axis = figure.add_subplot(2, 2, i + 1, projection="3d")
        heavy = np.asarray(example["heavy_atom_coordinates"])
        axis.scatter(*heavy.T, c="0.75", s=12, alpha=.65)
        for feature in example["query"]["features"]:
            kind = feature["type_name"]
            if kind not in colors:
                colors[kind] = palette(len(colors) % 10)
            axis.scatter(*feature["xyz"], color=colors[kind], s=45,
                         edgecolor="black", linewidth=.4)
        axis.set_title(f"{chr(65 + i)}   {FAMILY_LABELS[example['family']]}", fontsize=9, pad=2)
        for coordinate in [axis.xaxis, axis.yaxis, axis.zaxis]:
            coordinate.set_major_locator(MaxNLocator(3))
            coordinate.set_tick_params(labelsize=8, pad=0)
        axis.set_xlabel("x (Å)", fontsize=8, labelpad=1)
        axis.set_ylabel("y (Å)", fontsize=8, labelpad=1)
        axis.set_zlabel("z (Å)", fontsize=8, labelpad=1)
    handles = [Line2D([], [], marker="o", ls="", color=color, label=labels[kind])
               for kind, color in colors.items()]
    handles.append(Line2D([], [], marker="o", ls="", color="0.75", label="Ligand heavy atom"))
    figure.legend(handles=handles, loc="lower center", bbox_to_anchor=(.5, .01),
                  ncol=3, fontsize=8, frameon=False, handletextpad=.4, columnspacing=1.5)
    outputs = save_figure(figure, SUPPORTING / "cdpkit-query-family-examples")
    plt.close(figure)
    return outputs


def main() -> None:
    coverage = pd.read_csv(HERE / "coverage-primary.csv")
    paired_ligand = pd.read_csv(HERE / "paired-ligand-only.csv")
    diversity = pd.read_csv(HERE / "diversity-summary.csv")
    scope = pd.read_csv(HERE / "query-scope.csv")
    validity = pd.read_csv(HERE / "validity-method-counts.csv")
    reference = reference_coverage(coverage)
    if len(reference) != 4 * 8 * 4:
        raise ValueError("Reference coverage archive is incomplete")

    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 9,
            "axes.titlesize": 10,
            "axes.labelsize": 8.8,
            "xtick.labelsize": 8,
            "ytick.labelsize": 8,
            "axes.edgecolor": "#8B929A",
            "axes.labelcolor": "#142E43",
            "text.color": "#142E43",
            "xtick.color": "#535D68",
            "ytick.color": "#535D68",
            "axes.linewidth": 0.65,
            "pdf.fonttype": 42,
            "svg.fonttype": "none",
            "svg.hashsalt": "cdpkit-pharmacophore-mixture-v2",
            "savefig.facecolor": "white",
        }
    )

    outputs = render_main_figure(reference, diversity)
    SUPPORTING.mkdir(parents=True, exist_ok=True)
    outputs.extend(render_supporting_coverage(reference))
    outputs.extend(render_supporting_grid(coverage))
    outputs.extend(render_query_examples())

    build_main_table(coverage, diversity)
    build_supporting_tables(coverage, paired_ligand, scope, diversity, validity)
    outputs.extend(
        [
            ROOT / "tables" / "pharmacophore-mixture.tex",
            ROOT / "tables" / "supporting-pharmacophore-mixture.tex",
        ]
    )

    inputs = [
        HERE / "coverage-primary.csv",
        HERE / "paired-k20.csv",
        HERE / "paired-ligand-only.csv",
        HERE / "diversity-summary.csv",
        HERE / "query-scope.csv",
        HERE / "validity-method-counts.csv",
        HERE / "query-example-geometries.json",
        HERE / "generator-separation-grid.pdf",
        ROOT / "sampling-data/palette.json",
        Path(__file__),
    ]
    (HERE / "rendered-files.json").write_text(
        json.dumps(
            {
                "inputs": {str(path.relative_to(ROOT)): sha256(path) for path in inputs},
                "outputs": {str(path.relative_to(ROOT)): sha256(path) for path in outputs},
            },
            indent=2,
        )
        + "\n"
    )


if __name__ == "__main__":
    main()
