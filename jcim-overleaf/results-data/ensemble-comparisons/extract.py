"""Optional extraction from the external LoQI archive and existing production statistics."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
DATA = HERE.parent


def digest(path):
    with path.open("rb") as stream:
        return hashlib.sha256(stream.read()).hexdigest()


def extract_loqi(path):
    pools = np.load(path)
    i = list(pools["methods"]).index("loqi_raw_fixed")
    selected = np.load(DATA / "qwen-v2/ref/candidate_rmsds.npz")["mol_ids"]
    order = pd.Index(pools["mol_ids"]).get_indexer(selected)
    assert len(set(selected)) == len(selected) == 1044 and min(order) >= 0
    assert (pools["n_candidates"][i, order] == 1000).all()
    rmsd = pools["rmsd"][i, order]
    pd.DataFrame(
        {
            "ligand_id": selected,
            "passing": np.isfinite(rmsd).sum(axis=1),
            "hits_050": (rmsd <= 0.5).sum(axis=1),
            "hits_075": (rmsd <= 0.75).sum(axis=1),
        }
    ).to_csv(HERE / "loqi-hit-counts.csv", index=False)


def extract_production(hashes):
    validation = DATA / "production-validation"
    sources = json.loads((validation / "sources.json").read_text())

    def read(name):
        key = name + "-summary.json"
        path = Path(sources[key]["source"]).with_name("molecule_summary.parquet")
        hashes[name + "/molecule_summary.parquet"] = digest(path)
        cols = [
            "ligand_id",
            "total_atom_count",
            "attempts",
            "validation_profile_sha256",
            "generation_succeeded",
            "structural_valid",
            "any_structural_valid",
        ]
        df = pd.read_parquet(path, columns=cols).set_index("ligand_id", verify_integrity=True)
        assert not df.index.hasnans and not df.isna().any().any()
        assert (df.validation_profile_sha256 == sources["validation_profile_sha256"]).all()
        assert (df.any_structural_valid == (df.structural_valid > 0)).all()
        totals = json.loads((validation / key).read_text())["generators"]["__all__"]
        for column, field in zip(
            ["attempts", "generation_succeeded", "structural_valid", "any_structural_valid"],
            [
                "requested_attempts",
                "successful_generations",
                "structurally_valid_conformers",
                "molecules_with_any_valid",
            ],
        ):
            assert df[column].sum() == totals[field]
        return df

    q = read("qwen")
    l = pd.concat([read("loqi-lt128"), read("loqi-ge128")], verify_integrity=True)
    assert len(q) == len(l) == 1763929
    l = l.loc[q.index]
    assert q.total_atom_count.equals(l.total_atom_count) and (q.attempts == 10 * l.attempts).all()
    groups = pd.DataFrame(
        {
            "atoms_ge128": q.total_atom_count >= 128,
            "qwen_pass": q.any_structural_valid,
            "loqi_pass": l.any_structural_valid,
        }
    )
    groups.value_counts(sort=False).rename("molecules").reset_index().to_csv(
        HERE / "production-overlap.csv", index=False
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("loqi_archive", type=Path)
    args = parser.parse_args()
    hashes = {"ref_protocol/ref/candidate_rmsds.npz": digest(args.loqi_archive)}
    extract_loqi(args.loqi_archive)
    extract_production(hashes)
    (HERE / "external-inputs.json").write_text(json.dumps(hashes, indent=2) + "\n")
