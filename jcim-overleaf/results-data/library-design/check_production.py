"""Independent checks on structure-level counts used by the production displays."""

import os
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem import rdMolAlign

root = Path(__file__).resolve().parent
d = pd.read_csv(root / "data/figure-7.csv")
assert len(d) == d.ligand_id.nunique() == 600
assert d.passing_clusters.le(d.passing).all()
assert (d.q_attempts == 10 * d.l_attempts).all()
assert (d.q_only_clusters + d.l_only_clusters + d.both_clusters == d.passing_clusters).all()
assert (d.passing_clusters.eq(0) == d.passing.eq(0)).all()
assert d.match_slots.eq(d.l_attempts).all()
assert d[["saved", "passing"]].sum().to_list() == [426096, 384311]


def check(rec):
    name = rec.ligand_id
    sample = np.load(Path(os.environ["AUDIT_CACHE"]) / (name + ".npz"))
    mol = Chem.Mol(sample["mol"].tobytes())
    coords = np.concatenate((sample["x"], sample["y"])).astype(float)
    mask = np.r_[sample["v"], sample["w"]]
    assert mask.sum() == rec.passing and len(mask) == rec.saved
    for x in coords:
        c = Chem.Conformer(mol.GetNumAtoms())
        c.SetPositions(x)
        mol.AddConformer(c, assignId=True)
    rng = np.random.default_rng([20261215, int(name.split("_")[-1], 16)])
    order = rng.permutation(len(mask))
    order = order[mask[order]]
    # Recount using direct alignments only against representatives. GetBestRMS
    # mutates the probe, so restore the original coordinates before each pair.
    probe = Chem.Mol(mol)
    probe.RemoveAllConformers()
    probe.AddConformer(Chem.Conformer(mol.GetNumAtoms()), assignId=True)
    pc = probe.GetConformer(0)
    centers = []
    for i in order:
        for j in centers:
            pc.SetPositions(coords[i])
            if rdMolAlign.GetBestRMS(probe, mol, prbId=0, refId=j) < 0.5:
                break
        else:
            centers.append(int(i))
    assert len(centers) == rec.passing_clusters, (name, len(centers), rec.passing_clusters)
    return rec.bin, len(centers)


if __name__ == "__main__":
    subset = d.sort_values("ligand_id").groupby("bin").head(1)
    records = list(subset.itertuples(index=False, name=None))
    from types import SimpleNamespace

    with ProcessPoolExecutor(max_workers=5) as pool:
        results = list(pool.map(check, [SimpleNamespace(**dict(zip(d.columns, r))) for r in records]))
    print("Independent direct RMSD counts matched one structure per group:", results)
