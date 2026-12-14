"""Audit reference matching on the trusted, post-filter coordinate bundle."""
import argparse
import csv
import hashlib
import json
import math
import multiprocessing
import pickle
from pathlib import Path

from rdkit import Chem, RDLogger, rdBase
from rdkit.Chem import rdMolAlign, rdMolDescriptors


def checked(root, entry):
    path = root / entry['relative_path']
    with path.open('rb') as f:
        if hashlib.file_digest(f, 'sha256').hexdigest() != entry['sha256']:
            raise ValueError(path)
    return path


def strip(mol):
    try:
        return Chem.RemoveHs(mol)
    except Exception:
        try:
            return Chem.RemoveHs(mol, sanitize=False)
        except Exception:
            return mol


def audit(task):
    RDLogger.DisableLog('rdApp.*')
    root, ref, pools = task
    path = checked(root, ref)
    crystal = Chem.MolFromMol2File(str(path), removeHs=False)
    if crystal is None:
        crystal = Chem.MolFromMol2File(str(path), removeHs=False, sanitize=False)
    target = strip(crystal)
    rotors = rdMolDescriptors.CalcNumRotatableBonds(target, rdMolDescriptors.NumRotatableBondsOptions.Strict)
    results = []
    for pool in pools:
        path = checked(root, pool)
        if path.suffix == '.pickle':
            with path.open('rb') as f:
                molecules = pickle.load(f)
        else:
            molecules = Chem.SDMolSupplier(str(path), removeHs=False) if pool['bytes'] else []
        n = fallback = failed = 0
        best = math.inf
        for mol in molecules:
            n += 1
            a = strip(mol)
            if a.GetNumAtoms() != target.GetNumAtoms():
                failed += 1
                continue
            try:
                rmsd = rdMolAlign.GetBestRMS(a, target, prbId=0, refId=0)
            except Exception:
                fallback += 1
                pairs = [(i, i) for i in range(a.GetNumAtoms())]
                try:
                    rmsd = rdMolAlign.AlignMol(a, target, prbCid=0, refCid=0, atomMap=pairs)
                except Exception:
                    failed += 1
                    continue
            if math.isfinite(rmsd):
                best = min(best, rmsd)
            else:
                failed += 1
        results.append([ref['panel'], ref['molecule'], pool['method'], n, fallback, failed,
                        best if math.isfinite(best) else '', rotors])
    return results


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('bundle', type=Path)
    parser.add_argument('output', type=Path)
    parser.add_argument('--workers', type=int, default=8)
    args = parser.parse_args()
    manifest = (args.bundle / 'manifest.json').read_bytes()
    print(rdBase.rdkitVersion, hashlib.sha256(manifest).hexdigest(), flush=True)
    refs, pools = {}, {}
    for record in json.loads(manifest):
        if record['panel'] not in ('core', 'ref') or not record['exists']:
            continue
        key = record['panel'], record['molecule']
        if record['role'] == 'reference':
            refs[key] = record
        elif record['role'] == 'evaluated_pool':
            pools.setdefault(key, []).append(record)
    assert len(refs) == len(pools) == 1138
    tasks = [(args.bundle, ref, pools[key]) for key, ref in refs.items()]
    with args.output.open('x', newline='') as out, multiprocessing.Pool(args.workers) as workers:
        writer = csv.writer(out, lineterminator='\n')
        writer.writerow(['panel', 'mol_id', 'method', 'pairs', 'fallback', 'failed', 'best', 'rotors'])
        for i, rows in enumerate(workers.imap_unordered(audit, tasks), start=1):
            writer.writerows(rows)
            if i % 50 == 0:
                print(i, flush=True)
                out.flush()
