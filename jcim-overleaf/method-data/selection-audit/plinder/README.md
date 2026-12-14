# PLINDER identity-selection evidence, 6 November 2026

The author description is preserved in `../../plinder23-selection-provenance.md`.
This archive adds the original frozen shortlist and independently checks its
frequencies and the current 22 identities against the locally available source tables.
`sources.json` records original and archived hashes; `checks.json` records the checks.
The large source tables are identified by hash rather than copied here.

The source table has 690,692 ligand-instance rows and 51,280 complete InChIKey groups.
The saved physicochemical screen has 25,392 rows. All three saved frequency fields
for all 23 shortlisted identities agree with direct aggregation of the source table.
All 22 evaluated identities and SMILES match the shortlist; bortezomib is the sole
removed identity. No physicochemical screen or experimental-coordinate cleaning was
rerun. Current tables and scores are unchanged.

## September filtering workflow is separate from v2 training provenance

The local September 14 copies of `dodock_similarity_filter_audit.py` and
`filter_serialized_jsonl_by_smiles.py` are archived here with `queries.csv`.
The latter contains exactly 285 CASF and 23 PLINDER queries, with the PLINDER queries
matching canonicalized shortlist SMILES. No PoseBench or Platinum queries are present.

The audit script finds exclusions with 2,048-bit radius-2 Morgan fingerprints,
chirality disabled, and Tanimoto strictly greater than 0.4. It supports FPSim2 and
NumKong search and records closest queries, similarity, source attribution and counts.
The separate writer loads `geom_smiles`, compares it with JSONL `canonical_smiles`,
removes every matching record, keeps retained records byte-for-byte, rebuilds uint64
byte-offset indices and writes counts. Its resume mode skips completed output files.
Finding excluded molecules and writing a filtered corpus are distinct steps.

These scripts do not establish the exact training input of a particular checkpoint.
The four evaluated v2 models instead have executed October corpus and normalized-key
exclusion manifests in `../../training-audit/`. Do not substitute this simpler
September procedure for that documented pipeline or use it to infer the older
step-64,000 checkpoint's lineage. That mapping remains a TODO.

## PLINDER-22 coordinate reconstruction

[instances.csv](instances.csv) preserves extraction order and the source archive,
member, status and relative SDF path of all 2,470 shortlisted instances. Archive
names are relative to `https://storage.googleapis.com/plinder/2024-06/v2/systems/`.
The 15 unresolved rows record attempted paths and have no local SDF. System IDs
can repeat. Use the member paths to identify individual ligand files.

Run the following from this directory with RDKit (verified with 2025.09.6),
NumPy and SciPy. The first argument is the directory containing the unpacked
PLINDER system directories, or the original extraction directory containing
`raw/`. Omit `--cleaned` to verify membership without the evaluated SDF files.

```bash
python verify_references.py /path/to/systems --cleaned /path/to/evaluated_sdfs
```

The original 3DMolGen loader is `process_druglike_dataset` in
`src/molgen3D/data_processing/process_test_dataset.py` at commit
`4ce5d177e5176f999e59057cf4682b63ff3643f9`. Replaying it reproduced the
2,450-pose intermediate byte for byte. Of 2,455 extracted SDFs, three BMF and
two FOM records failed the graph comparison. The loader retained stereochemical
discrepancies for separate review. The PLINDER SDFs define the incoming
coordinates and chemical forms. We did not independently process PDB alternate
locations or assign new protonation states or tautomers.

[verify_references.py](verify_references.py) independently reconstructs the
selection from the indexed SDFs. The original archive downloader and clustering
script were unavailable. For the 22 retained ligands, connected components at
symmetry-corrected heavy-atom RMSD < 0.05 Å and the lowest source index per
component reproduce every member list and representative in
[reference-records.csv](../../../plinder22-data/reference-records.csv) after
removing three stereochemical mismatches. The threshold applies to links, so
two members of a component can be farther apart. No reflection is allowed.
The optional coordinate check uses rigid alignment to compare each selected
pose to the corresponding evaluated SDF, which was stored in an anchor-based
frame. The largest observed RMSD was 0.000102 Å.

| Original input or output | SHA-256 |
| --- | --- |
| `conformer_manifest.tsv` | `fb1ada974195c33139234ce0c3bccbc9770363c10cb311688fc5f4d3207c6d43` |
| `process_test_dataset.py` | `09d49fe4bc16509cc99ffd84a2517d4a6058168a024ec9c6536bf1c07e477b6e` |
| `druglike_smi.pickle` | `8d3f8eccd4dc4edd081bdfc3247d9e7e2149360fbe6ba7f6f5e3ec24d307fd56` |
