#!/usr/bin/env python3
"""Validate the archived allocation evidence and its rendered paper assets."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
LIGAND_FAMILIES = ["individual_ligand", "shared_ligand"]


def digest(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def paired_difference(
    frame: pd.DataFrame,
    family: str,
    budget: int,
    left: str,
    right: str,
) -> tuple[float, float, float]:
    rows = frame[
        (frame["family"] == family)
        & (frame["budget"] == budget)
        & (
            ((frame["left"] == left) & (frame["right"] == right))
            | ((frame["left"] == right) & (frame["right"] == left))
        )
    ]
    assert len(rows) == 1, (family, budget, left, right)
    row = rows.iloc[0]
    if row["left"] == left:
        return row["difference"], row["ci_low"], row["ci_high"]
    return -row["difference"], -row["ci_high"], -row["ci_low"]


def main() -> None:
    provenance = json.loads((HERE / "provenance.json").read_text())
    for name, expected in provenance["archived_files"].items():
        assert digest(HERE / name) == expected, name
    for record in provenance["source_files"].values():
        path = Path(record["path"])
        if path.is_file():
            assert digest(path) == record["sha256"], path

    rendered = json.loads((HERE / "rendered-files.json").read_text())
    for name, expected in rendered["inputs"].items():
        assert digest(ROOT / name) == expected, name
    for name, expected in rendered["outputs"].items():
        assert digest(ROOT / name) == expected, name

    coverage = pd.read_csv(HERE / "coverage-primary.csv")
    paired = pd.read_csv(HERE / "paired-k20.csv")
    paired_ligand = pd.read_csv(HERE / "paired-ligand-only.csv")
    diversity = pd.read_csv(HERE / "diversity-summary.csv")
    assert (
        len(coverage) == 2688
        and len(paired) == 12
        and len(paired_ligand) == 224
        and len(diversity) == 64
    )

    reference = coverage[
        (coverage["condition"] == "6/6") & np.isclose(coverage["radius_angstrom"], 0.5)
    ]
    ligand_reference = reference[reference["family"].isin(LIGAND_FAMILIES)]
    ligand_means = ligand_reference.pivot_table(
        index=["family", "budget"], columns="recipe", values="coverage"
    )
    expected = {
        ("individual_ligand", 20, "loqi", "qwen"): (0.0996559, 0.0050695, 0.1950935),
        ("shared_ligand", 20, "loqi", "qwen"): (0.1459853, 0.0243874, 0.2764553),
        ("individual_ligand", 1000, "qwen", "loqi"): (0.0555556, 0.0079365, 0.1158730),
        ("shared_ligand", 1000, "qwen", "loqi"): (0.0284879, -0.0506266, 0.1353571),
        ("shared_ligand", 1000, "qwen90_loqi10", "qwen50_loqi50"): (
            -0.0029761, -0.0291451, 0.0167686
        ),
    }
    for key, values in expected.items():
        np.testing.assert_allclose(
            paired_difference(paired_ligand, *key), values, atol=5e-7
        )

    for family, budget in [
        ("individual_ligand", 100),
        ("individual_ligand", 500),
    ]:
        pure = max(
            ["qwen", "loqi"],
            key=lambda recipe: ligand_means.loc[(family, budget), recipe],
        )
        assert paired_difference(
            paired_ligand, family, budget, "qwen50_loqi50", pure
        )[1] > 0

    for family in LIGAND_FAMILIES:
        rdkit = max(
            ["rdkit_raw", "rdkit_minimized"],
            key=lambda recipe: ligand_means.loc[(family, 1000), recipe],
        )
        difference = paired_difference(
            paired_ligand, family, 1000, "qwen50_loqi50", rdkit
        )
        assert difference[1] > 0

    diversity_reference = diversity[
        np.isclose(diversity["cluster_radius"], 0.5)
    ].pivot(index="budget", columns="recipe", values="clusters")
    for budget in [20, 100, 500, 1000]:
        row = diversity_reference.loc[budget]
        assert (
            row["qwen"]
            > row["qwen90_loqi10"]
            > row["qwen75_loqi25"]
            > row["qwen50_loqi50"]
            > row["loqi"]
        )
    np.testing.assert_allclose(
        diversity_reference.loc[
            1000,
            [
                "qwen",
                "qwen90_loqi10",
                "qwen75_loqi25",
                "qwen50_loqi50",
                "loqi",
            ],
        ],
        [279.627273, 273.597727, 256.736364, 220.456818, 100.677273],
        atol=5e-7,
    )

    shared_endpoint = ligand_means.loc[("shared_ligand", 1000)]
    np.testing.assert_allclose(
        shared_endpoint[
            ["qwen90_loqi10", "qwen75_loqi25", "qwen50_loqi50"]
        ],
        [0.9340, 0.9369, 0.9370],
        atol=5e-5,
    )
    assert (
        shared_endpoint["qwen50_loqi50"]
        - shared_endpoint["qwen90_loqi10"]
        < 0.0031
    )

    main_table = (ROOT / "tables" / "pharmacophore-mixture.tex").read_text()
    supporting_table = (ROOT / "tables" / "supporting-pharmacophore-mixture.tex").read_text()
    figure = (ROOT / "figures" / "figure-pharmacophore-mixture.svg").read_text()
    results = (ROOT / "results.tex").read_text()
    methods = (ROOT / "methods.tex").read_text()
    discussion = (ROOT / "discussion.tex").read_text()
    conclusions = (ROOT / "conclusions.tex").read_text()
    appendix = (ROOT / "evaluation-protocol-appendix.tex").read_text()
    figure_definitions = (ROOT / "figures.tex").read_text()
    for token in [
        "49.92",
        "64.52",
        "57.27",
        "62.23",
        "65.45",
        "92.70",
        "89.85",
        "93.40",
        "93.69",
        "93.70",
        "68.83",
        "279.63",
        "273.60",
        "256.74",
        "220.46",
        "100.68",
        "102.42",
    ]:
        assert token in main_table, token
    for recipe in ["qwen", "loqi", "qwen90_loqi10", "qwen75_loqi25", "qwen50_loqi50", "rdkit_minimized"]:
        assert f">{shared_endpoint[recipe]:.2%}</text>" in figure, recipe
        assert f">{diversity_reference.loc[1000, recipe]:.1f}</text>" in figure, recipe
    scope = pd.read_csv(HERE / "query-scope.csv").set_index("family")
    eligible = reference[["family", "queries", "parents", "molecules"]].drop_duplicates()
    assert len(eligible) == 4 and scope.queries.sum() == 57459 and scope.parents.sum() == 809
    assert scope.variants.sum() == 19153 and (scope.queries == 3 * scope.variants).all()
    assert scope.parents_with_queries.sum() == 795
    primary = coverage[["family", "condition", "radius_angstrom", "queries"]].drop_duplicates()
    assert len(primary) == 4 * 7 * 3
    assert primary.groupby("family").queries.sum().equals(scope.primary_records)
    assert scope.primary_records.sum() == 35688
    assert "one record at each of three tolerances" in supporting_table
    for value in ["19,153", "35,688", "795", "809"]:
        assert value in appendix
    for row in eligible.itertuples():
        total = scope.loc[row.family]
        counts = [total.queries, total.parents, total.molecules_with_queries,
                  row.queries, row.parents, row.molecules]
        label = row.family.replace("_", " ").capitalize()
        assert label + " & " + " & ".join(f"{v:,}" for v in counts) in supporting_table
        assert f"$n={row.molecules}$" in supporting_table
    assert "21,947" in supporting_table and "added 53" in supporting_table
    assert "21,999 & $>99.99$" in supporting_table
    assert "90:10 minus 50:50 & -0.30 [-2.91, 1.68]" in supporting_table
    assert "2,688" in appendix and "57,459" in appendix
    assert "shared-ligand" in results and "53.1 more clusters" in results
    assert "precomputed conformers" in methods and "9:1 Qwen--LoQI" in methods
    assert "cached conformers" in " ".join(appendix.split())
    assert r"Table~\ref{tab:pharmacophore-types}" in methods
    assert all(f"{row.family.replace('_', ' ').capitalize()} &" in appendix
               for row in eligible.itertuples())
    assert (
        "59 additional decoding attempts" in appendix
        and "retained 53 additions" in appendix
        and "90:10" in appendix
    )
    assert "shared-ligand queries" in figure_definitions
    assert "Generation effort and computational cost differed between sources" in " ".join(appendix.split())
    assert "did not identify a uniquely optimal ratio" in discussion
    assert "90:10" in conclusions and "similar pharmacophore coverage" in conclusions

    rendered_sources = "\n".join(
        path.read_text()
        for path in [
            ROOT / "acs-template.tex",
            ROOT / "introduction.tex",
            ROOT / "methods.tex",
            ROOT / "results.tex",
            ROOT / "discussion.tex",
            ROOT / "conclusions.tex",
            ROOT / "evaluation-protocol-appendix.tex",
            ROOT / "cdpkit-pharmacophore-appendix.tex",
            ROOT / "figures.tex",
            ROOT / "supporting-content.tex",
        ]
    )
    for obsolete in [
        "fig:pharmacophore-query",
        "generator-blind extension",
        "Protein-context pharmacophore-query matching",
    ]:
        assert obsolete not in rendered_sources, obsolete
    print(
        "Verified 2,688 primary coverage cells, 224 stringent ligand-only contrasts, "
        "all archived/rendered hashes, and the shared-ligand coverage--diversity claims."
    )


if __name__ == "__main__":
    main()
