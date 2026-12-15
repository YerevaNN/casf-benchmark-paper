"""Reproduce the exploratory recovery contrasts and union of passing outputs."""

import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import hypergeom

HERE = Path(__file__).resolve().parent
DATA = HERE.parent
QWEN = "qwen_1p7b_v2_coordtoken_step41054"


def paired(label, a, b):
    d = 100 * (np.asarray(a, float) - np.asarray(b, float))
    assert d.ndim == 1 and np.isfinite(d).all()
    rng = np.random.default_rng(20261214)
    boot = np.concatenate([rng.choice(d, (500, len(d))).mean(axis=1) for _ in range(40)])
    lo, hi = np.quantile(boot, [0.025, 0.975])
    return {
        "contrast": label,
        "n": len(d),
        "first": 100 * np.mean(a),
        "second": 100 * np.mean(b),
        "difference_pp": d.mean(),
        "lower": lo,
        "upper": hi,
    }


def compare():
    pl = pd.read_csv(DATA.parent / "plinder22-data/per-molecule.csv")
    contrasts = []
    for key in ["cov_r_0p75", "cov_p_0p75"]:
        values = pl.pivot(index="name", columns="label", values=key)
        assert len(values) == 22
        contrasts.append(paired(key + " LoQI minus Qwen", values.loqi_druglike, values[QWEN]))

    q = np.load(DATA / "qwen-v2/ref/candidate_rmsds.npz")
    assert list(q["methods"]) == [QWEN + "_fixed"]
    ids = q["mol_ids"]
    rmsd = q["rmsd"][0]
    l = (
        pd.read_csv(HERE / "loqi-hit-counts.csv")
        .set_index("ligand_id", verify_integrity=True)
        .loc[ids]
    )
    sat = pd.read_csv(DATA / "casf-saturation-policy/per-ligand.csv")
    s = sat.drop_duplicates("ligand_id").set_index("ligand_id").loc[ids]
    assert (s.qwen_pool_pb_passing == np.isfinite(rmsd).sum(axis=1)).all()
    assert (s.loqi_pool_pb_passing == l.passing).all()
    bonds = s.rotatable_bonds_strict.to_numpy()
    tiers = np.select([bonds <= 2, bonds == 3, bonds == 4], [10, 90, 700], default=1000)
    prod = np.select([bonds <= 2, bonds == 3, bonds == 4], [10, 100, 800], default=1000)
    n = len(ids)
    assert n == 1044 and tiers.sum() == 555 * 480 + 489 * 470 == 496230
    totals = {
        "uniform": n * 1000,
        "even": tiers.sum(),
        "tiered": tiers.sum(),
        "production": (prod + prod // 10).sum(),
    }
    review = pd.DataFrame({"attempts": totals})
    endpoints = pd.read_csv(DATA / "ref-panel/per-entry.csv")
    for threshold, column in [(0.5, "hits_050"), (0.75, "hits_075")]:
        qhits, lhits = (rmsd <= threshold).sum(axis=1), l[column].to_numpy()
        for source, hits in [(QWEN, qhits), ("loqi_raw", lhits)]:
            ref = endpoints[endpoints.method == source + "_fixed"].set_index("mol_id").loc[ids]
            np.testing.assert_array_equal(
                hits > 0, ref["casf_hit_" + str(threshold).replace(".", "p")].fillna(0)
            )

        def mix(nq, nl, qhits=qhits, lhits=lhits):
            # Nonpassing or unfilled slots are misses out of 1,000 attempts per source.
            return 1 - hypergeom.pmf(0, 1000, qhits, nq) * hypergeom.pmf(0, 1000, lhits, nl)

        uniform = mix(900, 100)
        even = (555 * mix(432, 48) + 489 * mix(423, 47)) / n
        tiered = mix(tiers * 9 // 10, tiers // 10)
        production = mix(prod, prod // 10)
        review[column] = [100 * x.mean() for x in (uniform, even, tiered, production)]
        contrasts.append(paired(f"{threshold} tiered minus uniform", tiered, uniform))
        contrasts.append(paired(f"{threshold} tiered minus even", tiered, even))
        if threshold == 0.75:
            assert np.array_equal([sum(tiers == k) for k in np.unique(tiers)], [343, 180, 148, 373])
            for k in np.unique(tiers):
                ix = tiers == k
                contrasts.append(paired(f"tier {k}", tiered[ix], even[ix]))

            # Candidate curves cap each budget at the actual available pool.
            def gain(h, size):
                return (h > 0) - hypergeom.sf(0, size, h, np.minimum(size, 10))

            contrasts.append(
                paired(
                    "10 to 1000 gain, Qwen minus LoQI",
                    gain(qhits, q["n_candidates"][0]),
                    gain(lhits, 1000),
                )
            )
    review.to_csv(HERE / "schedule.csv", index_label="policy", float_format="%.8f")
    pd.DataFrame(contrasts).to_csv(HERE / "contrasts.csv", index=False, float_format="%.8f")


def production():
    overlap = pd.read_csv(HERE / "production-overlap.csv")
    both = overlap.qwen_pass & overlap.loqi_pass
    assert not overlap.duplicated(["atoms_ge128", "qwen_pass", "loqi_pass"]).any()
    assert len(overlap) == 8 and overlap.molecules.sum() == 1763929
    rows = {}
    for method, names in [("Qwen", ["qwen"]), ("LoQI", ["loqi-lt128", "loqi-ge128"])]:
        items = [
            json.loads((DATA / "production-validation" / f"{name}-summary.json").read_text())[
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
    output.to_csv(HERE / "production.csv")


if __name__ == "__main__":
    compare()
    production()
