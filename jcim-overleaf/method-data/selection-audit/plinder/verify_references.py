"""Reconstruct PLINDER-22 membership from the indexed ligand SDFs."""
import argparse
import csv
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
from rdkit import Chem
from rdkit.Chem import rdMolAlign
from scipy.sparse.csgraph import connected_components

HERE = Path(__file__).resolve().parent
RECORDS = HERE.parents[2] / "plinder22-data" / "reference-records.csv"


def distance(a, b):
    return rdMolAlign.GetBestAlignmentTransform(a, b, maxMatches=100000, reflect=False)[0]


def groups(molecules):
    edges = np.zeros((len(molecules), len(molecules)), dtype=bool)
    for i, mol in enumerate(molecules):
        for j in range(i):
            edges[i, j] = distance(mol, molecules[j]) < 0.05
    count, labels = connected_components(edges, directed=False)
    return [np.flatnonzero(labels == k).tolist() for k in range(count)]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path, help="Extracted PLINDER systems or conformers directory")
    parser.add_argument("--cleaned", type=Path, help="Optional evaluated CCD.sdf directory")
    args = parser.parse_args()
    with (HERE / "druglike_curated_shortlist.tsv").open() as f:
        targets = {r["ccd"]: Chem.MolFromSmiles(r["smiles"]) for r in csv.DictReader(f, delimiter="\t")}
    with (HERE / "instances.csv").open() as f:
        instances = list(csv.DictReader(f))
    assert len(targets) == 23 and len(instances) == 2470
    assert Counter(r["status"] for r in instances) == {"extracted": 2455, "identity_not_found": 15}

    poses, systems = defaultdict(list), defaultdict(list)
    mismatches = Counter()
    for row in instances:
        if row["status"] != "extracted":
            continue
        ccd = row["ccd"]
        path = args.root / row["member"]
        if not path.exists():
            path = args.root / row["local_sdf"]
        mol = Chem.RemoveHs(Chem.SDMolSupplier(str(path), removeHs=True, sanitize=True)[0])
        if Chem.MolToSmiles(mol, isomericSmiles=False) != Chem.MolToSmiles(targets[ccd], isomericSmiles=False):
            mismatches[ccd] += 1
            continue
        # Reproduce the coordinate precision of the RDKit binary intermediate.
        poses[ccd].append(Chem.Mol(mol.ToBinary()))
        systems[ccd].append(row["member"].split("/")[0])
    assert mismatches == {"BMF": 3, "FOM": 2}
    assert set(poses) == set(targets) and len(poses["BO2"]) == 189
    del poses["BO2"]
    assert sum(map(len, poses.values())) == 2261

    expected = defaultdict(list)
    with RECORDS.open() as f:
        for row in csv.DictReader(f):
            expected[row["ccd"]].append(row)
    assert set(poses) == set(expected)
    inverted, n_clusters, n_kept, max_error = set(), 0, 0, 0.0
    for ccd, mols in poses.items():
        retained = []
        for members in groups(mols):
            n_clusters += 1
            index = members[0]
            probe = Chem.Mol(mols[index])
            Chem.AssignStereochemistryFrom3D(probe, replaceExistingTags=True)
            if Chem.MolToSmiles(probe) != Chem.MolToSmiles(targets[ccd]):
                assert len(members) == 1
                inverted.add((ccd, index, systems[ccd][index][:4]))
                continue
            retained.append((index, members, systems[ccd][index]))
        recorded = [(int(r["reference_index"]), list(map(int, r["cluster_members_ref_idx"].split(","))),
                     r["system_id"]) for r in expected[ccd]]
        assert retained == recorded, ccd
        n_kept += len(retained)
        if args.cleaned:
            saved = list(Chem.SDMolSupplier(str(args.cleaned / f"{ccd}.sdf"), removeHs=True))
            assert len(saved) == len(retained), ccd
            for (i, _, _), ref in zip(retained, saved):
                assert int(ref.GetProp("reference_index")) == i
                max_error = max(max_error, distance(mols[i], ref))
    assert inverted == {("CLM", 75, "2uxp"), ("CLM", 76, "2uxp"), ("STO", 53, "2oic")}
    assert (n_clusters, n_kept) == (1070, 1067)
    print("Verified 22 ligands, 1,070 clusters, three stereo exclusions and all 1,067 representatives.")
    if args.cleaned:
        assert max_error < 0.0002, max_error
        print(f"Maximum aligned RMSD against evaluated SDFs = {max_error:.7f} Å")


if __name__ == "__main__":
    main()
