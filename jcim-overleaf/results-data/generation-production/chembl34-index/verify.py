"""Check the paper's ChEMBL counts and reconstruct the production input digest."""
import hashlib
import json
import sqlite3
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent


def read_json(name):
    return json.loads((HERE / name).read_text())


def verify(index):
    parent = read_json("parent-build.json")
    stereo = read_json("COMPLETION_AUDIT.json")
    hashes = {name: digest for digest, name in
              (line.split() for line in (HERE / "checksums.sha256").read_text().splitlines())}
    for name in ("COMPLETION_AUDIT.json", "selection_policy.yaml", "qwen_fsq_vocab.json"):
        assert hashlib.sha256((HERE / name).read_bytes()).hexdigest() == hashes[name]
    expected = hashes["generation_smiles_qwen_compatible.smi"]
    assert read_json("../qwen_campaign_complete.json")["qwen_index_sha256"] == expected
    assert expected in (HERE.parent / "loqi_technical_appendix.md").read_text()
    assert parent["candidate_parent_count"] - sum(parent["exclusion_counts"].values()) == 1780703
    assert 1780703 - parent["deduplicated_parent_count"] == stereo["source_records"] == 1780588
    assert stereo["status"] == "passed" and stereo["records_independently_audited"] == 1780588
    assert stereo["assignment_counts"]["rdkit_seeded_explicit_h_new_perception"] == 461246
    assert 1780588 - stereo["collapsed_duplicates"] == stereo["unique_ligands"] == 1769245
    assert 1769245 - stereo["unique_qwen_incompatible"] == stereo["unique_qwen_compatible"] == 1763929
    print("Build counts and both production checksums agree.")
    if index is None:
        return
    db = sqlite3.connect(index.resolve().as_uri() + "?mode=ro&immutable=1", uri=True)
    exclusions = db.execute("SELECT exclusion_reason, count(*) FROM exclusions GROUP BY 1")
    assert dict(exclusions) == parent["exclusion_counts"]
    rejected = db.execute("SELECT qwen_unsupported_tokens FROM ligands WHERE qwen_fsq_eligible=0")
    tokens = [json.loads(row[0]) for row in rejected]
    assert len(tokens) == 5316 and tokens.count(["%108"]) == 2
    assert sum(bool(items) and all("@" in token for token in items) for items in tokens) == 5314
    counts = db.execute("""
        SELECT count(*), sum(residual_nonrepresentable_stereo > 0),
               sum(residual_nonrepresentable_stereo)
        FROM ligands WHERE qwen_fsq_eligible=1
    """).fetchone()
    assert counts == (1763929, 466, 478)
    digest = hashlib.sha256()
    for smiles, key in db.execute("""
        SELECT canonical_isomeric_smiles, ligand_id FROM ligands WHERE qwen_fsq_eligible=1
        ORDER BY heavy_atom_count, qwen_fsq_token_count, ligand_id
    """):
        digest.update(f"{smiles}\t{key}\n".encode())
    db.close()
    assert digest.hexdigest() == expected
    print("Exclusions, residual sites and all ordered SMILES/ID pairs verified.")


if __name__ == "__main__":
    verify(Path(sys.argv[1]) if len(sys.argv) > 1 else None)
