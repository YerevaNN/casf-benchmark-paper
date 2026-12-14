"""Verify the frozen ref subset against archived metadata or official v2020 files."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import tarfile
import zipfile

HERE = Path(__file__).resolve().parent
PAPER = HERE.parents[2]


def sha256(data):
    return hashlib.sha256(data).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--local-archive', type=Path)
    parser.add_argument('--index-archive', type=Path)
    parser.add_argument('--ligand-archive', type=Path)
    args = parser.parse_args()
    supplied = [args.local_archive, args.index_archive, args.ligand_archive]
    if any(supplied) and not all(supplied):
        parser.error('Provide all three archive paths, or none for metadata validation.')

    provenance = json.loads((HERE / 'provenance.json').read_text())
    manifest = HERE / 'membership.csv'
    assert sha256(manifest.read_bytes()) == provenance['membership_sha256']
    rows = list(csv.DictReader(manifest.open()))
    by_id = {row['pdb_id']: row for row in rows}
    assert len(by_id) == len(rows) == 5316
    retained = {r['pdb_id'] for r in rows if r['input_subset'] == 'True'}
    core = {r['pdb_id'] for r in rows if r['casf2016_core'] == 'True'}
    final = {r['pdb_id'] for r in rows if r['final_ref_panel'] == 'True'}
    assert len(retained) == 4838 and len(core) == 266
    assert not retained & core
    assert len(set(by_id) - retained - core) == 212
    assert len(final) == 1044 and final <= retained
    selection = list(csv.DictReader((PAPER / 'results-data/ref-panel/selection.csv').open()))
    assert final == {r['ligand_id'][:4] for r in selection if r['selected'].lower() == 'true'}
    for k in retained:
        r = by_id[k]
        assert r['byte_identical'] == 'True'
        assert r['local_sha256'] == r['official_sha256']

    if all(supplied):
        for path, key in [(args.local_archive, 'local_archive_sha256'),
                          (args.index_archive, 'official_index_archive_sha256'),
                          (args.ligand_archive, 'official_ligand_archive_sha256')]:
            assert sha256(path.read_bytes()) == provenance[key], path
        with tarfile.open(args.index_archive, 'r:gz') as archive:
            member = next(m for m in archive if m.name.endswith('/INDEX_refined_data.2020'))
            data = archive.extractfile(member).read()
            assert sha256(data) == provenance['official_refined_index_sha256']
            ids = {line.split()[0].lower() for line in data.decode().splitlines()
                   if line and not line.startswith('#')}
            assert ids == set(by_id)
        with zipfile.ZipFile(args.local_archive) as archive:
            local = {Path(n).name[:4].lower(): archive.read(n)
                     for n in archive.namelist() if n.endswith('.mol2')}
            assert set(local) == retained
            assert len([n for n in archive.namelist() if n.endswith('.mol2')]) == len(local)
        seen = set()
        with tarfile.open(args.ligand_archive, 'r:gz') as archive:
            for member in archive:
                if not member.isfile() or not member.name.endswith('.mol2'):
                    continue
                k = Path(member.name).name[:4].lower()
                if k not in by_id:
                    continue
                assert k not in seen
                seen.add(k)
                data = archive.extractfile(member).read()
                assert sha256(data) == by_id[k]['official_sha256'], k
                if k in local:
                    assert data == local[k], k
                    assert sha256(local[k]) == by_id[k]['local_sha256'], k
        assert seen == set(by_id)
        print('Verified all 4,838 local MOL2 files byte-for-byte against official v2020 files.')
    print('Verified 5,316-entry inventory, frozen subset, 266 core exclusions, 212 other omissions, and final 1,044 entries.')


if __name__ == '__main__':
    main()
