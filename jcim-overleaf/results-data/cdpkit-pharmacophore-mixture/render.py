#!/usr/bin/env python3
"""Render the PLINDER-22 pharmacophore allocation figures and tables."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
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
COLORS = {
    "qwen": "#0072B2",
    "loqi": "#E69F00",
    "qwen90_loqi10": "#009E9A",
    "qwen75_loqi25": "#009E73",
    "qwen50_loqi50": "#7B3294",
    "qwen25_loqi75": "#CC79A7",
    "rdkit_raw": "#6F7A83",
    "rdkit_minimized": "#343B43",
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
    show_intervals: bool,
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
        if show_intervals:
            axis.fill_between(
                curve["budget"],
                100 * curve["ci_low"],
                100 * curve["ci_high"],
                color=COLORS[recipe],
                alpha=0.055,
                linewidth=0,
            )
    axis.set_ylim(18, 101)
    axis.set_yticks([20, 40, 60, 80, 100])
    axis.set_ylabel("Expected query coverage (%)")
    axis.set_title(title, loc="left", pad=8, fontweight="bold")
    style_axis(axis)


def plot_diversity(
    axis: plt.Axes,
    frame: pd.DataFrame,
    recipes: list[str],
    *,
    title: str,
) -> None:
    subset = frame[np.isclose(frame["cluster_radius"], REFERENCE_RADIUS)]
    for recipe in recipes:
        curve = subset[subset["recipe"] == recipe].sort_values("budget")
        if len(curve) != 4:
            raise ValueError(f"Expected four diversity budgets for {recipe}")
        axis.plot(
            curve["budget"],
            curve["clusters"],
            color=COLORS[recipe],
            marker=MARKERS[recipe],
            linestyle=LINESTYLES[recipe],
            markersize=4.3,
            linewidth=1.8,
            alpha=0.96,
        )
    axis.set_ylim(0, 305)
    axis.set_ylabel("Mean clusters per molecule")
    axis.set_title(title, loc="left", pad=8, fontweight="bold")
    axis.text(
        0.97,
        0.96,
        "0.5 Å RMSD clusters",
        transform=axis.transAxes,
        ha="right",
        va="top",
        fontsize=7.1,
        color="#66717A",
    )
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
    primary_n = (
        reference[reference["budget"] == 20]
        .groupby("family", as_index=True)["molecules"]
        .first()
    )
    scope_index = scope.set_index("family")
    scope_rows = []
    for family in FAMILIES:
        row = scope_index.loc[family]
        scope_rows.append(
            f"{FAMILY_LABELS[family]} & {int(row['queries']):,} & {int(row['parents']):,} & "
            f"{int(row['molecules_with_queries'])} & {int(primary_n.loc[family])} \\\\"
        )

    k1000 = reference[reference["budget"] == 1000].pivot(
        index="recipe", columns="family", values="coverage"
    )
    endpoint_diversity = diversity[
        (diversity["budget"] == 1000)
        & np.isclose(diversity["cluster_radius"], REFERENCE_RADIUS)
    ].set_index("recipe")
    endpoint_rows = []
    for index, recipe in enumerate(ALL_RECIPES):
        shade = "\\rowcolor{tableShade}\n" if index % 2 == 0 else ""
        values = " & ".join(
            f"{100 * k1000.loc[recipe, family]:.2f}" for family in FAMILIES
        )
        endpoint_rows.append(
            f"{shade}{LATEX_LABELS[recipe]} & {values} & "
            f"{endpoint_diversity.loc[recipe, 'clusters']:.2f} & "
            f"{endpoint_diversity.loc[recipe, 'effective_clusters']:.2f} \\\\"
        )

    validity_rows = []
    validity_index = validity.set_index("method")
    for index, recipe in enumerate(["qwen", "loqi", "rdkit_raw", "rdkit_minimized"]):
        row = validity_index.loc[recipe]
        shade = "\\rowcolor{tableShade}\n" if index % 2 == 0 else ""
        validity_rows.append(
            f"{shade}{LATEX_LABELS[recipe]} & {int(row['supplied']):,} & "
            f"{int(row['pb_pass']):,} & {int(row['coordinate_identity_pass']):,} & "
            f"{int(row['valid_for_coverage']):,} & "
            f"{100 * row['valid_for_coverage'] / row['supplied']:.2f} \\\\"
        )

    contrast_specs = [
        (20, "LoQI minus Qwen", "loqi", "qwen"),
        (1000, "Qwen minus LoQI", "qwen", "loqi"),
        (1000, "90:10 minus Qwen", "qwen90_loqi10", "qwen"),
        (1000, "75:25 minus Qwen", "qwen75_loqi25", "qwen"),
        (1000, "50:50 minus Qwen", "qwen50_loqi50", "qwen"),
        (1000, "50:50 minus 75:25", "qwen50_loqi50", "qwen75_loqi25"),
        (1000, "90:10 minus 75:25", "qwen90_loqi10", "qwen75_loqi25"),
        (1000, "50:50 minus RDKit minimized", "qwen50_loqi50", "rdkit_minimized"),
    ]
    contrast_rows = [
        f"{budget:,} & {label} & "
        f"{format_contrast(paired_contrast(paired, 'shared_ligand', budget, left, right))} \\\\"
        for budget, label, left, right in contrast_specs
    ]

    content = r"""% Rebuild with results-data/cdpkit-pharmacophore-mixture/render.py.
\begin{table}[htbp]
\centering\footnotesize
\caption{Scope of the four CDPKit pharmacophore-query families.}
\label{tab:cdpkit-query-scope}
\begin{tabular}{lrrrr}
\toprule
\textbf{Family} & \textbf{Queries} & \textbf{Parents} & \textbf{Any-query molecules} & \textbf{Reference-cell molecules} \\
\midrule
""" + "\n".join(scope_rows) + r"""
\bottomrule
\end{tabular}
\par\smallskip
\begin{minipage}{0.95\linewidth}\footnotesize
Query counts span all feature requirements and radii. The primary manuscript cell uses the main construction rule, six of six features, and a 0.5~\AA{} tolerance. Shared-family eligibility is lower because a supported shared hypothesis and held-out comparison could not be constructed for every molecule.
\end{minipage}
\end{table}

\begin{table*}[htbp]
\centering\footnotesize
\setlength{\tabcolsep}{3.2pt}
\caption{Expected stringent pharmacophore-query coverage and geometric breadth at budget 1,000.}
\label{tab:cdpkit-endpoint-coverage}
\begin{tabular}{lrrrrrr}
\toprule
\textbf{Allocation} & \shortstack{\textbf{Ind.}\\\textbf{ligand}} & \shortstack{\textbf{Shared}\\\textbf{ligand}} & \shortstack{\textbf{Ind.}\\\textbf{interaction}} & \shortstack{\textbf{Shared}\\\textbf{protein}} & \textbf{Clusters} & \shortstack{\textbf{Eff.}\\\textbf{clusters}} \\
\midrule
""" + "\n".join(endpoint_rows) + r"""
\bottomrule
\end{tabular}
\par\smallskip
\begin{minipage}{0.95\linewidth}\footnotesize
Coverage values are percentages for the six-of-six, 0.5~\AA{} condition. Mean greedy and exponential-Shannon effective cluster counts use a 0.5~\AA{} RMSD threshold and average 20 reproducible draws across 22 molecules. Qwen is listed first in mixed allocations. Coverage averages subsets within a parent, parents within a molecule, and then molecules equally.
\end{minipage}
\end{table*}

\begin{table}[htbp]
\centering\footnotesize
\caption{Candidate validity accounting for the pharmacophore allocation experiment.}
\label{tab:cdpkit-validity}
\begin{tabular}{lrrrrr}
\toprule
\textbf{Source} & \textbf{Cached} & \textbf{PB pass} & \textbf{Coordinate identity pass} & \textbf{Final valid} & \textbf{Valid (\%)} \\
\midrule
""" + "\n".join(validity_rows) + r"""
\bottomrule
\end{tabular}
\par\smallskip
\begin{minipage}{0.95\linewidth}\footnotesize
Counts pool 1,000 cached conformers for each of 22 molecules. A final valid conformer passes PoseBusters, stored-graph identity, and coordinate-derived identity checks. Rejected entries consume cached-conformer budget and are not replaced.
\end{minipage}
\end{table}

\begin{table}[htbp]
\centering\footnotesize
\caption{Paired shared-ligand coverage contrasts under the stringent query condition.}
\label{tab:cdpkit-shared-contrasts}
\begin{tabular}{rll}
\toprule
\textbf{Budget} & \textbf{Contrast} & \textbf{Difference (pp [95\% interval])} \\
\midrule
""" + "\n".join(contrast_rows) + r"""
\bottomrule
\end{tabular}
\par\smallskip
\begin{minipage}{0.95\linewidth}\footnotesize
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
    figure, axes = plt.subplots(1, 2, figsize=(7.2, 3.2))
    plot_coverage(
        axes[0],
        reference,
        "shared_ligand",
        MAIN_RECIPES,
        show_intervals=True,
        title="A   Shared-ligand coverage",
    )
    plot_diversity(
        axes[1],
        diversity,
        MAIN_RECIPES,
        title="B   Geometric breadth",
    )
    handles = [
        Line2D(
            [],
            [],
            color=COLORS[recipe],
            marker=MARKERS[recipe],
            linestyle=LINESTYLES[recipe],
            markersize=4.5,
            linewidth=1.8,
            label=LABELS[recipe],
        )
        for recipe in MAIN_RECIPES
    ]
    figure.legend(
        handles=handles,
        loc="upper center",
        ncol=3,
        frameon=False,
        fontsize=8.1,
        bbox_to_anchor=(0.53, 1.0),
    )
    figure.subplots_adjust(left=0.09, right=0.985, bottom=0.16, top=0.78, wspace=0.32)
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
            show_intervals=False,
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
             ("gated_match_fraction", "B   Valid matching conformers / cached conformers", .48)]
    for row, (metric, title, title_y) in enumerate(specs):
        paired = selected.pivot(index=["family", "condition", "radius_angstrom"],
                                columns="recipe", values=metric)
        differences = 100 * (paired.qwen - paired.loqi)
        assert len(differences) == 84 and np.isfinite(differences).all()
        limit = max(1., float(differences.abs().max()))
        figure.text(.075, title_y, title, fontsize=8.5)
        for col, family in enumerate(families):
            axis = axes[row, col]
            values = differences.loc[family].unstack("radius_angstrom").loc[conditions, radii]
            image = axis.imshow(values, aspect="auto", cmap="RdBu", vmin=-limit, vmax=limit)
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
                          color="white" if abs(value) > .55 * limit else "black")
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
            "axes.labelcolor": "#29323C",
            "text.color": "#29323C",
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
