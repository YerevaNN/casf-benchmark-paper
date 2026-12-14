# ChEMBL 34 production index

The starting point was the [ChEMBL 34 SQLite release](https://doi.org/10.6019/CHEMBL.database.34).
Its archive SHA-256 matches the release checksum and `parent-build.json`.
The parent builder is in `YerevaNN/casf-benchmark` at
`17bd3ff428ecf83ab713112af43516fb3728c225`. The files
`src/casf_benchmark/chembl_index/{builder,strict_stereo}.py` at
`e312f9424c78928d90e307f7e9a812beb0b6d062` match the two source hashes in
`COMPLETION_AUDIT.json`. The latter revision is identified by file hashes
because the stereo job did not record a Git revision.

## Parent selection

The database contained 2,431,025 molecule dictionary entries. Of 1,921,044
small molecules, 1,819,079 had no different parent in `molecule_hierarchy`.
Requiring structure type MOL or BOTH and a nonempty canonical SMILES in
`compound_structures` left 1,814,406 candidate parents. Activity annotations
did not determine eligibility. The exact element, charge, size and token
limits are in `selection_policy.yaml` and `qwen_fsq_vocab.json`.

| First failed check, in evaluation order | Parents excluded |
| --- | ---: |
| SMILES parsing | 2 |
| Disconnected structure | 1,785 |
| Unsupported element | 139 |
| Radical | 395 |
| Fewer than 5 heavy atoms | 199 |
| More than 70 heavy atoms | 17,012 |
| More than 20 strict rotatable bonds | 13,542 |
| Molecular weight above 1,000 Da | 454 |
| Unsupported Qwen token before stereo assignment | 175 |
| Total | 33,703 |

Merging 115 repeated canonical isomeric SMILES among 1,780,703 passing parents
left 1,780,588 inputs. The parent ID for each source structure is retained in
the alias mapping. The source ligand identifier uses the first 24 hexadecimal
digits of the SHA-256 of the canonical isomeric SMILES, prefixed by `ch34_`.

## Stereochemical assignment and generation eligibility

The builder uses RDKit 2026.09.2 with modern stereo perception and non-tetrahedral
chirality enabled. It considers unassigned sites only. Each round uses a seed
derived from SHA-256 of the policy namespace, source ligand ID and zero-based
round, separated by null bytes. RDKit enumerates up to 64 unique isomers per
pass without embedding. It tries implicit hydrogens first and repeats with
explicit hydrogens when needed. For square-planar, trigonal-bipyramidal and
octahedral sites, the builder selects a permutation deterministically from the
seed, atom index and stereo type.

Candidates are reread from canonical isomeric SMILES. Among unseen candidates
with the fewest unresolved sites, the smallest SHA-256 of the namespace, source
ID and candidate SMILES breaks ties. The procedure repeats until complete or
until no further choice is available, with a limit of eight rounds. The audit
recomputed each mapping and checked connectivity and specified stereochemistry.
One assignment was selected for generation wherever alternatives were available.
Its biological relevance is unknown.

The procedure left 1,319,342 SMILES unchanged and changed 461,246. After merging
11,343 duplicate outputs, 1,769,245 unique structures remained. Of those, 5,314
required unsupported stereo tokens and two had the unsupported ring token
`%108` under the index tokenizer. All 1,763,929 eligible structures were used
by both generators. The 478 residual potential stereo sites across 466 retained
structures are flagged in `generation_compatibility.csv.gz`. Preserve stereo-defining
explicit hydrogens when reading the index.

## Verification

`checksums.sha256` records the original production filenames and digests. The
full index and mappings are separate release files. Running the script without
arguments checks the archived summaries and production receipts. Passing the
final index database also checks the exclusion breakdown, residual sites and
the SHA-256 of the ordered SMILES and ID stream regenerated from SQLite.

```bash
python verify.py
python verify.py /path/to/generation_index_v4_explicit_encodable_stereo/chembl34_generation_index.sqlite
```
