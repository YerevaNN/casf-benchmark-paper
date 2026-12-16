"""Read archived conformers and validation masks. Requires access to local releases."""

import hashlib
import json
import os
import zlib
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from rdkit import Chem

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data"
PAPER = ROOT.parents[1]
CACHE = Path(os.environ["AUDIT_CACHE"])
CACHE.mkdir(exist_ok=True, parents=True)
SOURCES = json.loads((PAPER / "results-data/production-validation/sources.json").read_text())
GROUPS = ["0-2", "3", "4", "5-6", "7-8", "9+"]
SEED = 20261215


def make_sample():
    hashes = json.loads((DATA / "production-sources.json").read_text())

    def read(key):
        f = Path(SOURCES[key + "-summary.json"]["source"]).with_name("molecule_summary.parquet")
        assert hashlib.sha256(f.read_bytes()).hexdigest() == hashes[key + "/molecule_summary.parquet"]
        cols = [
            "ligand_id",
            "shard_id",
            "task_name",
            "target_ordinal",
            "rotatable_bond_count",
            "total_atom_count",
            "heavy_atom_count",
            "attempts",
            "generation_succeeded",
            "structural_valid",
            "validation_profile_sha256",
        ]
        df = pd.read_parquet(f, columns=cols).set_index("ligand_id", verify_integrity=True)
        df["release"] = key
        return df

    q = read("qwen")
    l = pd.concat([read("loqi-lt128"), read("loqi-ge128")], verify_integrity=True)
    assert len(q) == len(l) == 1763929
    l = l.loc[q.index]
    assert q.validation_profile_sha256.eq(SOURCES["validation_profile_sha256"]).all()
    for col in [
        "rotatable_bond_count",
        "total_atom_count",
        "heavy_atom_count",
        "validation_profile_sha256",
    ]:
        assert q[col].equals(l[col])
    assert q.attempts.eq(10 * l.attempts).all()
    large = q.total_atom_count.ge(128)
    assert large.sum() == 4760
    for source, rate in [(q, 18.12), (l, 20.12)]:
        group = source.loc[large]
        assert round(100 * group.structural_valid.sum() / group.generation_succeeded.sum(), 2) == rate
    # LoQI has separate release summaries for these groups. Save matching Qwen counts.
    qwen_groups = q.groupby(large.rename("atoms_ge128")).agg(
        unique_ligands=("structural_valid", "size"),
        successful_generations=("generation_succeeded", "sum"),
        structurally_valid_conformers=("structural_valid", "sum"),
        molecules_with_any_valid=("structural_valid", lambda x: x.gt(0).sum()),
    )
    qwen_groups.to_csv(DATA / "qwen-validity-by-size.csv")
    overlap = pd.DataFrame({
        "atoms_ge128": large,
        "qwen_pass": q.structural_valid.gt(0),
        "loqi_pass": l.structural_valid.gt(0),
    })
    overlap.value_counts().sort_index().rename("molecules").to_csv(DATA / "production-overlap.csv")
    q["bin"] = pd.cut(q.rotatable_bond_count, [-1, 2, 3, 4, 6, 8, 20], labels=GROUPS)
    assert q.bin.notna().all()
    rng = np.random.default_rng(SEED)
    samples = []
    strata = []
    for label, df in q.groupby("bin", observed=True, sort=True):
        # Stable order within heavy-atom count. Equal numbers from five rank blocks.
        df = df.sort_index().sort_values("heavy_atom_count", kind="stable")
        for block, ranks in enumerate(np.array_split(np.arange(len(df)), 5), 1):
            sub = df.iloc[ranks]
            sel = sub.iloc[rng.choice(len(sub), 20, replace=False)].copy()
            sel["size_block"] = block
            samples.append(sel)
            strata.append(
                (
                    label,
                    block,
                    len(sub),
                    int(sub.heavy_atom_count.min()),
                    int(sub.heavy_atom_count.max()),
                    len(sel),
                )
            )
    pd.DataFrame(
        strata, columns=["bin", "size_block", "population", "min_heavy", "max_heavy", "sample"]
    ).to_csv(DATA / "figure-7-strata.csv", index=False)
    qsmall = pd.concat(samples)
    lsmall = l.loc[qsmall.index]
    assert len(qsmall) == qsmall.index.nunique() == 600
    fixed = ["bin", "size_block", "rotatable_bond_count", "heavy_atom_count", "total_atom_count"]
    cols = [
        "shard_id",
        "task_name",
        "target_ordinal",
        "release",
        "attempts",
        "generation_succeeded",
        "structural_valid",
    ]
    out = pd.concat(
        [qsmall[fixed], qsmall[cols].add_prefix("q_"), lsmall[cols].add_prefix("l_")], axis=1
    )
    out.to_csv(DATA / "figure-7-sample.csv")
    print(out.groupby("bin", observed=True).size(), flush=True)
    return out.reset_index()


def span(z, start, count):
    meta = json.loads((z / ".zarray").read_text())
    assert (
        meta["zarr_format"] == 2
        and meta["order"] == "C"
        and meta["dtype"] == "<f4"
        and not meta["filters"]
    )
    assert meta["shape"][1] == meta["chunks"][1] == 3 and start + count <= meta["shape"][0]
    size = meta["chunks"][0]
    chunks = []
    for i in range(start // size, (start + count - 1) // size + 1):
        payload = (z / f"{i}.0").read_bytes()
        if meta["compressor"]:
            assert meta["compressor"]["id"] == "zlib"
            payload = zlib.decompress(payload)
        chunks.append(np.frombuffer(payload, dtype="<f4").reshape(size, 3))
    return np.vstack(chunks)[start % size : start % size + count]


def retrieve(record, tag, paths):
    name = record.ligand_id
    get = lambda field: getattr(record, tag + "_" + field)
    release = get("release")
    key = get("shard_id") if tag == "q" else get("task_name") + "/" + get("shard_id")
    shard, validation = paths[release, key]
    e = pq.read_table(
        shard / "ensembles.parquet",
        columns=[
            "ligand_id",
            "expected_atom_count",
            "scheduled_attempts",
            "coordinate_start",
            "coordinate_atom_rows",
        ],
        filters=[("ligand_id", "=", name)],
        use_threads=False,
    )
    assert e.num_rows == 1
    m = e.to_pylist()[0]
    assert m["scheduled_attempts"] == get("attempts")
    # Both archives record each molecule contiguously, with offsets in atom rows.
    count = m["expected_atom_count"]
    assert m["coordinate_atom_rows"] == count * get("generation_succeeded")
    a = pq.read_table(
        shard / "attempts.parquet",
        columns=["ligand_id", "attempt_id", "status", "coordinate_offset", "coordinate_count"],
        filters=[("ligand_id", "=", name)],
        use_threads=False,
    ).to_pandas()
    v = pq.read_table(
        validation,
        columns=["ligand_id", "attempt_id", "structural_valid"],
        filters=[("ligand_id", "=", name)],
        use_threads=False,
    ).to_pandas()
    a = a.merge(v, on=["ligand_id", "attempt_id"], how="inner", validate="one_to_one").sort_values(
        "attempt_id"
    )
    assert len(a) == len(v) == get("attempts") and np.array_equal(a.attempt_id, np.arange(len(a)))
    assert a.structural_valid.sum() == get("structural_valid") and not a.structural_valid.isna().any()
    b = a[a.status == "success"].copy()
    assert len(b) == get("generation_succeeded") and b.structural_valid.sum() == get("structural_valid")
    assert b.coordinate_count.eq(count).all()
    assert np.array_equal(
        np.sort(b.coordinate_offset), m["coordinate_start"] + count * np.arange(len(b))
    )
    if len(b):
        coords = span(
            shard / "coordinates.zarr", m["coordinate_start"], m["coordinate_atom_rows"]
        ).reshape(len(b), count, 3)
        coords = coords[((b.coordinate_offset.to_numpy() - m["coordinate_start"]) // count).astype(int)]
    else:
        coords = np.empty((0, count, 3), dtype=float)
    assert np.isfinite(coords).all()
    sdf = (shard / "topologies.sdf").read_bytes()
    pos = sdf.index(name.encode())
    low = sdf.rfind(b"$$$$\n", 0, pos)
    start = low + 5 if low >= 0 else 0
    stop = sdf.index(b"$$$$", pos)
    topology = Chem.MolFromMolBlock(sdf[start:stop].decode(), sanitize=True, removeHs=False)
    assert topology is not None and topology.GetNumAtoms() == count
    heavy = [x.GetIdx() for x in topology.GetAtoms() if x.GetAtomicNum() > 1]
    assert len(heavy) == record.heavy_atom_count
    for atom in topology.GetAtoms():
        atom.SetIntProp("source_index", atom.GetIdx())
    no_h = Chem.RemoveAllHs(topology)
    assert [x.GetIntProp("source_index") for x in no_h.GetAtoms()] == heavy
    no_h.RemoveAllConformers()
    return (
        no_h,
        coords[:, heavy, :],
        b.structural_valid.to_numpy(dtype=bool),
        b.attempt_id.to_numpy(dtype=int),
    )


def get_paths():
    paths = {}
    for release in ["qwen", "loqi-lt128", "loqi-ge128"]:
        root = Path(SOURCES[release + "-execution"]["release_root"])
        if release == "qwen":
            for m in pq.read_table(root / "source_manifest.parquet").to_pylist():
                paths[release, m["shard_id"]] = (
                    Path(m["source_path"]),
                    root / m["validation_conformers"],
                )
        else:
            profile = Path(SOURCES[release + "-summary.json"]["source"]).parent.name
            for m in pq.read_table(root / "generated_dataset/transfer_manifest.parquet").to_pylist():
                key = "/".join(Path(m["firebird_path"]).parts[-2:])
                shard = Path(m["ysu_path"])
                assert (release, key) not in paths
                paths[release, key] = (shard, shard / "validation" / profile / "conformers.parquet")
    return paths


def prepare(sample):
    paths = get_paths()

    def one(record):
        target = CACHE / (record.ligand_id + ".npz")
        if target.exists():
            return
        q, x, v, qi = retrieve(record, "q", paths)
        l, y, w, li = retrieve(record, "l", paths)
        # Atom correspondence on the shared input graph, including stereochemistry.
        assert q.GetNumBonds() == l.GetNumBonds()
        assert Chem.MolToSmiles(q) == Chem.MolToSmiles(l), (
            record.ligand_id,
            Chem.MolToSmiles(q),
            Chem.MolToSmiles(l),
        )
        idx = l.GetSubstructMatch(q, useChirality=True)
        assert len(idx) == q.GetNumAtoms()
        np.savez(
            target,
            mol=np.frombuffer(q.ToBinary(), dtype="u1"),
            x=x,
            y=y[:, idx, :],
            v=v,
            w=w,
            qi=qi,
            li=li,
        )

    with ThreadPoolExecutor(max_workers=5) as executor:
        for i, _ in enumerate(executor.map(one, sample.itertuples(index=False))):
            if i % 50 == 0:
                print("Read", i + 1, flush=True)


if __name__ == "__main__":
    sample = make_sample()
    prepare(sample)
