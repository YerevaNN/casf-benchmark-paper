"""Assemble compact, portable figure and table inputs from the local paper snapshots."""

import json
from pathlib import Path
from shutil import copyfile

import numpy as np
import pandas as pd
from scipy.stats import hypergeom

p = Path(__file__).resolve().parents[2]
r = p / "results-data"
s = r / "ensemble-comparisons"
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
copyfile(s / "schedule.csv", d / "table-2.csv")
copyfile(s / "contrasts.csv", d / "paired-contrasts.csv")
assert np.array_equal(
    pd.read_csv(s / "production.csv", index_col=0).values,
    pd.read_csv(d / "table-3.csv", index_col=0).values,
)
matched = combined.query("cohort!='plinder'")
targets = pd.read_csv(a / "table3.csv")
merged = targets.query("budget=='chembl_count'").merge(
    matched, on=["cohort", "method", "n_total"], validate="one_to_one"
)
for col1, col2 in [
    ("recovery", "recovery_0p75"),
    ("clusters", "clusters_0p5"),
    ("distance_x", "distance_y"),
]:
    assert np.allclose(merged[col1], merged[col2]), (col1, col2)
matched.drop(columns="status").to_csv(d / "support-matched.csv", index=False)
targets.query("budget=='fixed'").drop(columns="status").to_csv(d / "support-fixed.csv", index=False)
combined.query("n_defined>0")[
    ["method", "cohort", "clusters_0p5", "distance", "n_defined", "n_total"]
].to_csv(d / "figure-1.csv", index=False)
copyfile(p / "sampling-data/palette.json", d / "palette.json")
labels = ["Qwen", "LoQI", "FlowR", "NExT-Mol"]
keys = json.loads((p / "sampling-data/display.json").read_text())["methods"]
pkeys = [
    "qwen_1p7b_v2_coordtoken_step41054",
    "loqi_druglike",
    "flowr_druglike",
    "nextmol_dmt_l_druglike",
]
paired = raw[raw.label.isin(pkeys[:2])]
columns = ["label", "name", "num_true_confs", "n_generated", "cov_r_075", "cov_p_075"]
pair = paired[columns].sort_values(["label", "name"])
pair.to_csv(d / "figure-2.csv", index=False)
amp = pair[(pair.name == "Amprenavir") & (pair.label == pkeys[1])].iloc[0]
assert amp.n_generated == 1000 and np.isclose(amp.cov_p_075 * amp.n_generated, 4)
assert round(100 * hypergeom.pmf(0, 1000, 4, 100), 1) == 65.6
refs = pd.read_csv(r / "plinder-sampling/plinder-reference-hit-counts.csv")
hit = refs.pivot(index=["smiles", "reference_index"], columns="method", values="n_hits")[pkeys[:2]]
pools = refs.pivot(index=["smiles", "reference_index"], columns="method", values="n_generated")[
    pkeys[:2]
]
assert len(hit) == 1067 and not hit.isna().any().any()
common = (hit > 0).groupby(level=0).mean()
assert len(common) == 22
ov = pd.DataFrame(
    {
        "Both": hit.gt(0).all(axis=1),
        "Qwen only": hit.iloc[:, 0].gt(0) & hit.iloc[:, 1].eq(0),
        "LoQI only": hit.iloc[:, 1].gt(0) & hit.iloc[:, 0].eq(0),
        "Neither": hit.eq(0).all(axis=1),
    }
)
assert ov.sum().tolist() == [917, 64, 54, 32]
ov.groupby(level=0).sum().rename(index=paired.set_index("smiles").name.to_dict()).rename_axis(
    "ligand"
).to_csv(d / "figure-2-overlap.csv")
curves = []
for cohort, path in [
    ("plinder", r / "plinder-sampling"),
    ("core", p / "sampling-data"),
    ("ref", r / "core-ref-protocol/ref"),
]:
    if cohort == "plinder":
        z = pd.read_csv(path / "plinder-curves.csv").query("method in @pkeys")
        z = z.rename(columns={"coverage": "recovery"})
        z["method"] = z.method.map(dict(zip(pkeys, labels)))
    else:
        z = (
            pd.read_csv(path / "recovery_curves.csv")
            .query("method in @keys and threshold==0.75")[["method", "budget", "recovery"]]
            .copy()
        )
        z["method"] = z.method.map(dict(zip(keys, labels)))
        z["baseline"] = json.loads((path / "reference.json").read_text())["hit_rates"]["0.75"]
    z["cohort"] = cohort
    assert z.groupby("method").size().eq(63).all() and len(z) == 252
    curves.append(z)
pd.concat(curves).to_csv(d / "figure-3.csv", index=False)
cdp = r / "cdpkit-pharmacophore-mixture"
ph = pd.read_csv(cdp / "coverage-primary.csv")
ph = ph[(ph.family == "shared_ligand") & (ph.condition == "6/6") & (ph.radius_angstrom == 0.5)]
b = pd.read_csv(cdp / "diversity-summary.csv").query("cluster_radius==.5")
methods = [
    "qwen",
    "qwen90_loqi10",
    "qwen75_loqi25",
    "qwen50_loqi50",
    "qwen25_loqi75",
    "loqi",
    "rdkit_minimized",
]
ph = ph.query("budget==1000").set_index("recipe").loc[methods]
assert (ph.molecules == 19).all() and (ph.queries == 601).all()
c = b.query("budget==1000").set_index("recipe").loc[methods]
w = [m.loc["Qwen 1.7B FSQ", "cov_r_075"] * 100]
mix_ligands = {}
for k in [90, 75, 50, 25, 0]:
    assert (pools.to_numpy() >= [k * 10, 1000 - k * 10]).all()
    values = 1 - np.prod(
        hypergeom.pmf(0, pools.to_numpy(), hit.to_numpy(), [k * 10, 1000 - k * 10]), axis=1
    )
    by = pd.Series(values, index=hit.index).groupby(level=0).mean() * 100
    mix_ligands[k] = by
    w.append(by.mean())
w.append(m.loc["RDKit minimized", "cov_r_075"] * 100)

pd.DataFrame(
    dict(
        recipe=methods,
        bound_shape_pct=w,
        shared_feature_pct=100 * ph.coverage,
        mean_clusters=c.clusters,
    )
).to_csv(d / "figure-4.csv", index=False)
# Reuse the same random indices across ligands ordered by name.
per_ligand = pd.DataFrame(mix_ligands).rename(index=paired.set_index("smiles").name.to_dict()).sort_index()
assert np.isclose(per_ligand.loc["Amprenavir", 90], 19.65691557)
per_ligand.to_csv(d / "figure-4-by-ligand.csv", index_label="ligand")
delta = per_ligand[50] - per_ligand[90]
draws = np.random.default_rng(20261214).integers(0, len(delta), (20000, len(delta)))
lower, upper = np.quantile(delta.to_numpy()[draws].mean(axis=1), [0.025, 0.975])
omit = (delta.sum() - delta) / (len(delta) - 1)
assert np.allclose([delta.mean(), lower, upper, omit["Amprenavir"]], [2.94533, -0.769795, 8.55232, 0.551573])
pd.DataFrame({"50_minus_90_pp": delta, "mean_omitting_ligand": omit}).to_csv(
    d / "mixture-contrasts.csv", index_label="ligand"
)
print(f"50:50 minus 90:10 in points: {delta.mean():.2f} ({lower:.2f}, {upper:.2f})")

copyfile(r / "size-flexibility/figure5-strata.csv", d / "figure-5.csv")
rules = pd.read_csv(r / "casf-saturation-policy/policy-summary.csv")
rules.query("policy=='qwen90_loqi10'").to_csv(d / "figure-6.csv", index=False)
print("All cross-checks passed")
