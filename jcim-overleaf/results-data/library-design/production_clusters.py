"""Count greedy heavy-atom RMSD clusters, with a fixed 0.5 Angstrom radius."""

import json
import os
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem import rdMolAlign

DATA = Path(__file__).resolve().parent / "data"
CACHE = Path(os.environ["AUDIT_CACHE"])


def clusters(distance, order):
    # Representatives never move. Count within-set and joint membership.
    centers = np.empty(len(order), dtype=int)
    assignments = np.empty(len(order), dtype=int)
    count = 0
    for j, idx in enumerate(order):
        if count:
            ds = distance[idx, centers[:count]]
            nearest = ds.argmin()
            if ds[nearest] < 0.5:
                assignments[j] = nearest
                continue
        assignments[j] = count
        centers[count] = idx
        count += 1
    return count, assignments


def measure(name):
    path = CACHE / (name + ".json")
    if path.exists():
        return json.loads(path.read_text())
    with np.load(CACHE / (name + ".npz")) as d:
        mol = Chem.Mol(d["mol"].tobytes())
        xyz = np.concatenate([d["x"], d["y"]]).astype(np.float64)
        valid = np.r_[d["v"], d["w"]]
        q = len(d["x"])
        q_ids = d["qi"]
    n = len(xyz)
    conf = Chem.Conformer(mol.GetNumAtoms())
    for x in xyz:
        conf.SetPositions(x)
        mol.AddConformer(conf, assignId=True)
    rmsd = np.zeros((n, n))
    i, j = np.tril_indices(n, k=-1)
    rmsd[i, j] = rdMolAlign.GetAllConformerBestRMS(
        mol, numThreads=1, maxMatches=1000000, symmetrizeConjugatedTerminalGroups=True
    )
    rmsd[j, i] = rmsd[i, j]
    assert np.isfinite(rmsd).all()
    for a, b in [(n - 1, 0), (n - 1, n // 2), (min(q, n - 1), max(0, q - 1))]:
        check = rdMolAlign.GetBestRMS(Chem.Mol(mol), mol, prbId=a, refId=b)
        assert abs(check - rmsd[a, b]) < 1e-5, (name, a, b, check, rmsd[a, b])
    # Randomly interleave both saved sources without prioritizing either generator.
    rng = np.random.default_rng([20261215, int(name.split("_")[1], 16)])
    order = rng.permutation(n)
    count, full = clusters(rmsd, order)
    keep = valid[order]
    represented = len(np.unique(full[keep]))
    passing = order[keep]
    n_pass, labels = clusters(rmsd, passing)
    q_labels = set(labels[passing < q])
    l_labels = set(labels[passing >= q])
    assert len(q_labels | l_labels) == n_pass
    q_pass = passing[passing < q]
    l_pass = passing[passing >= q]
    qc = clusters(rmsd, q_pass)[0]
    lc = clusters(rmsd, l_pass)[0]
    q_first = clusters(rmsd, np.r_[q_pass, l_pass])[0]
    l_first = clusters(rmsd, np.r_[l_pass, q_pass])[0]
    # Equal-attempt comparison, retaining failed slots in the sampled budgets.
    # LoQI has one saved geometry per scheduled slot in the final releases.
    slots = n - q
    q_match = []
    for _ in range(20):
        take = rng.choice(10 * slots, size=slots, replace=False)
        mask = np.isin(q_ids[q_pass], take)
        q_match.append(clusters(rmsd, q_pass[mask])[0])
    result = dict(
        ligand_id=name,
        saved=n,
        passing=len(passing),
        saved_clusters=count,
        represented_after_checks=represented,
        passing_clusters=n_pass,
        q_only_clusters=len(q_labels - l_labels),
        both_clusters=len(q_labels & l_labels),
        l_only_clusters=len(l_labels - q_labels),
        q_separate=qc,
        l_separate=lc,
        q_first=q_first,
        l_first=l_first,
        match_slots=slots,
        q_matched=np.mean(q_match),
    )
    assert q_first >= qc and l_first >= lc and represented <= count
    path.write_text(json.dumps(result))
    return result


if __name__ == "__main__":
    sample = pd.read_csv(DATA / "figure-7-sample.csv", dtype={"bin": str})
    names = [n for n in sample.ligand_id if (CACHE / (n + ".npz")).exists()]
    if len(names) != len(sample):
        raise RuntimeError("Incomplete coordinate cache. Run production_sample.py first.")
    with ProcessPoolExecutor(max_workers=int(os.getenv("WORKERS", "10"))) as ex:
        pending = [ex.submit(measure, n) for n in reversed(names)]
        results = []
        for task in as_completed(pending):
            results.append(task.result())
            if len(results) % 25 == 0:
                print("Measured", len(results), "of", len(names), flush=True)
    d = sample.merge(pd.DataFrame(results), on="ligand_id", validate="one_to_one")
    assert (d.passing == d.q_structural_valid + d.l_structural_valid).all()
    assert (d.saved == d.q_generation_succeeded + d.l_generation_succeeded).all()
    assert (d.match_slots == d.l_attempts).all()
    d.drop(
        columns=[
            k for k in sample if ("shard" in k or "ordinal" in k or "task" in k or "release" in k)
        ]
    ).to_csv(DATA / "figure-7.csv", index=False)
    print(
        d.groupby("bin")[
            [
                "saved_clusters",
                "passing_clusters",
                "q_only_clusters",
                "l_only_clusters",
                "both_clusters",
            ]
        ].median()
    )
