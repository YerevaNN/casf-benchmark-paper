"""Recompute the release statistics in Table S23 from the extracted Parquet files."""

import argparse
import hashlib
import json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.compute as pc
import pyarrow.parquet as pq

METRICS = ["radius_gyration_A", "npr1", "npr2", "mmff94s_kcal_mol"]
DESCRIPTORS = [
    "molecular_weight",
    "logp",
    "tpsa_A2",
    "hbd",
    "hba",
    "strict_rotatable_bonds",
    "ring_count",
    "fraction_csp3",
    "heavy_atom_count",
    "total_atom_count",
]


def read_part(root, part):
    f = pq.ParquetFile(
        root / part["properties"], read_dictionary=["generator", "ligand_id"]
    )
    rows = f.read(columns=["ligand_id", "generator", *METRICS], use_threads=False)
    generators = rows["generator"].combine_chunks()
    loqi = pc.equal(generators.dictionary, "loqi").to_numpy(zero_copy_only=False)[
        generators.indices.to_numpy()
    ]
    assert loqi.sum() == part["counts"]["loqi"]
    assert len(rows) == sum(part["counts"].values())
    ids = rows["ligand_id"].combine_chunks()
    codes = ids.indices.to_numpy()
    values = [rows[key].to_numpy() for key in METRICS]
    # Compute medians on integer keys and decode each structure only once.
    grouped = (
        pd.Series(values[-1]).groupby([codes, loqi], sort=False).agg(["size", "median"])
    )
    indices = grouped.index.get_level_values(0).to_numpy()
    sources = grouped.index.get_level_values(1).to_numpy()
    grouped.index = pd.MultiIndex.from_arrays(
        [ids.dictionary.take(indices).to_pylist(), np.where(sources, "loqi", "qwen")],
        names=["ligand_id", "generator"],
    )
    return grouped, (loqi, values)


def summarize(root):
    manifest = (root / "dataset.json").read_bytes()
    meta = json.loads(manifest)
    mols = pd.read_parquet(
        root / "molecules.parquet",
        columns=["ligand_id", "murcko_scaffold", *DESCRIPTORS],
    ).set_index("ligand_id")
    assert mols.index.is_unique and len(mols) == meta["molecules"]
    summary = {
        "release": root.name,
        "manifest_sha256": hashlib.sha256(manifest).hexdigest(),
        "supplement": meta["supplement"]["rows"],
        "nonempty_scaffolds": int(
            mols.loc[mols.murcko_scaffold.ne(""), "murcko_scaffold"].nunique()
        ),
        "templates_repaired": meta["templates_repaired"],
        "reviewed": meta["reviewed_conformers"],
        "xyz_differences": meta["rdkit_xyz_differences"],
        "xyz_difference_structures": meta["rdkit_xyz_difference_molecules"],
    }

    # Each structure's conformers from one generator occupy a single part.
    with ThreadPoolExecutor(4) as workers:
        groups, shapes = zip(
            *workers.map(lambda part: read_part(root, part), meta["files"])
        )
    per_structure = pd.concat(groups, verify_integrity=True).unstack("generator")
    assert per_structure.index.difference(mols.index).empty and len(
        per_structure
    ) == len(mols)
    counts = per_structure["size"]
    medians = per_structure["median"].dropna()
    gap = medians["qwen"] - medians["loqi"]
    mols["conformers"] = counts.sum(axis=1)
    summary["paired"] = {
        "both_sources": len(counts.dropna()),
        "both_scored": len(gap),
        "loqi_lower": int((gap > 0).sum()),
        "median_qwen_minus_loqi": round(float(gap.median()), 5),
    }
    summary["structure_quartiles"] = {
        key: np.quantile(mols[key], [0.25, 0.5, 0.75]).round(5).tolist()
        for key in ["conformers", *DESCRIPTORS]
    }

    loqi = np.concatenate([mask for mask, _ in shapes])
    for source, subset in [("qwen", ~loqi), ("loqi", loqi), ("combined", slice(None))]:
        summary[source] = {
            "structures": len(mols)
            if source == "combined"
            else int(counts[source].count()),
            "conformers": len(loqi[subset]),
        }
    for j, key in enumerate(METRICS):
        values = np.concatenate([x[j] for _, x in shapes])
        for source, subset in [
            ("qwen", ~loqi),
            ("loqi", loqi),
            ("combined", slice(None)),
        ]:
            selected = values[subset]
            if key == "mmff94s_kcal_mol":
                selected = selected[np.isfinite(selected)]
                summary[source]["scored"] = len(selected)
            summary[source][key] = round(float(np.median(selected)), 5)
    assert summary["combined"]["scored"] == meta["energy_status"]["evaluated"]
    assert len(loqi) == meta["conformers"]
    return summary


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("release", type=Path)
    print(json.dumps(summarize(parser.parse_args().release), indent=2))
