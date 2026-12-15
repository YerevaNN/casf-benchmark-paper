"""Reconstruct Tables 1 and 3 from the archived benchmark and production results."""

import json
from pathlib import Path

import numpy as np
import pandas as pd

p = Path(__file__).resolve().parents[2]
r = p / "results-data"
d = Path(__file__).resolve().parent / "data"
a = r / "three-dataset-tables"
m = pd.read_csv(r / "druglike_means.csv").set_index("display_label")
sd = pd.read_csv(r / "plinder-energy/summary.csv").set_index("label")
raw = pd.read_csv(r / "druglike_selected.csv")
labels = [
    "RDKit raw",
    "RDKit minimized",
    "Torsion raw",
    "Torsion minimized",
    "Torsional Diffusion",
    "MCF drugs-L",
    "NExT-Mol DMT-L",
    "FlowR",
    "Qwen 1.7B FSQ",
    "LoQI",
]
assert set(m.index) == set(labels)
combined = pd.read_csv(a / "table1.csv").merge(
    pd.read_csv(a / "table2.csv"), on=["method", "cohort", "n_total"], validate="one_to_one"
)
pl = combined.query("cohort=='plinder'").set_index("method").loc[labels]
rows = []
for name in labels:
    x = m.loc[name]
    y = sd.loc[name]
    g = raw[raw.label == x.label]
    assert len(g) == 22 and y.n_generated == g.n_generated.sum() and y.n_pb_pass == g.n_pb_pass.sum()
    assert np.allclose(
        [g.greedy_clusters_0p5.mean(), x.cov_r_075 * 100, x.cov_p_075, x.mat_r, x.pooled_pb_pass],
        [
            pl.loc[name, "clusters_0p5"],
            pl.loc[name, "recovery_0p75"],
            g.cov_p_075.mean(),
            pl.loc[name, "distance"],
            g.n_pb_pass.sum() / g.n_generated.sum(),
        ],
    )
    rows.append(
        [
            name,
            pl.loc[name, "clusters_0p5"],
            x.cov_r_075 * 100,
            x.cov_p_075 * 100,
            x.mat_r,
            100 * x.pooled_pb_pass,
            y.median_energy_std,
            int(y.n_molecules),
            pl.loc[name, "clusters_1p0"],
            pl.loc[name, "largest_percent"],
            pl.loc[name, "recovery_0p5"],
            100 * g.cov_p_0p5.mean(),
            x.mat_p,
            int(y.n_generated),
            int(y.n_pb_pass),
        ]
    )
t = pd.DataFrame(
    rows,
    columns=[
        "method",
        "mean_clusters_050",
        "coverage_pct",
        "precision_pct",
        "mat_r",
        "pooled_pb_pct",
        "median_energy_sd",
        "energy_n",
        "clusters_100",
        "largest_100_pct",
        "coverage_050_pct",
        "precision_050_pct",
        "mat_p",
        "supplied",
        "pb_pass",
    ],
)
t.to_csv(d / "table-1.csv", index=False)

# Structure counts use the union of passing identifiers across generators.
overlap = pd.read_csv(d / "production-overlap.csv")
both = overlap.qwen_pass & overlap.loqi_pass
assert not overlap.duplicated(["atoms_ge128", "qwen_pass", "loqi_pass"]).any()
assert len(overlap) == 8 and overlap.molecules.sum() == 1763929
rows = {}
for method, names in [("Qwen", ["qwen"]), ("LoQI", ["loqi-lt128", "loqi-ge128"])]:
    items = [
        json.loads((r / "production-validation" / f"{name}-summary.json").read_text())[
            "generators"
        ]["__all__"]
        for name in names
    ]
    rows[method] = {
        key: sum(item[key] for item in items)
        for key in [
            "requested_attempts",
            "successful_generations",
            "structurally_valid_conformers",
            "molecules_with_any_valid",
        ]
    }
    mask = overlap[method.lower() + "_pass"]
    assert rows[method]["molecules_with_any_valid"] == overlap.loc[mask, "molecules"].sum()
output = pd.DataFrame(rows)
output["Combined"] = output.sum(axis=1)
output.loc["molecules_with_any_valid", "Combined"] -= overlap.loc[both, "molecules"].sum()
output.loc["molecules_with_zero_valid"] = 1763929 - output.loc["molecules_with_any_valid"]
assert (
    output.loc["molecules_with_zero_valid", "Combined"]
    == overlap.loc[~(overlap.qwen_pass | overlap.loqi_pass), "molecules"].sum()
)
output.index = [
    "Generation attempts",
    "Saved geometries",
    "Passing geometries",
    "Structures with at least one pass",
    "Structures with no pass",
]
output.to_csv(d / "table-3.csv", index_label="Measure")
