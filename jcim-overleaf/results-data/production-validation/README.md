# Completed production structural validation

This archive supplies the closing Results, production Methods, Discussion, and
Supporting Table `production-validity`. It covers the full Qwen campaign and
both disjoint LoQI production components, not the one-million-attempt timing run.

All three releases have completion markers and matching validation-profile hashes.
Their original dataset summaries, statistics receipts, and check-level summaries
are copied here without modification. `sources.json` records original paths and
file hashes, plus the number of completed shard receipts and observed software
versions across all receipts (896 Qwen, 7,042 LoQI <128, 27 LoQI >=128).
The profile YAML's canonical JSON hash matches the release profile hash.
The check-level summaries include failed generation attempts as missing checks;
conditional validity in the manuscript uses successful generations only.
No validation or generation is rerun by this manuscript update.

Rebuild the SI table and combined headline counts with:

```bash
python jcim-overleaf/results-data/production-validation/build.py
```

The LoQI union sums counts over its disjoint molecular populations; pooled rates
are recomputed from those counts. It has no inferred joint bootstrap interval.
Qwen and LoQI cover the same input population, but budgets differ by design.
Table 3 adds the passing geometry counts and uses a separate
[join by structure identifier](../library-design/README.md) to count structures
with at least one passing conformer from either source. Passing conformers can
represent the same geometry.

The common profile tests identity, stereochemistry, and local geometry. Energy,
ensemble diversity, and experimental-conformation recovery are outside its scope.
[Table S15](../../tables/production-validity.tex) uses the two LoQI summaries
and [Qwen counts by size](../library-design/data/qwen-validity-by-size.csv).
The [extraction script](../library-design/production_sample.py) checks the input
hashes and matches identifiers and atom counts before aggregating. For the
same 4,760 structures with at least 128 atoms, 18.12% of saved Qwen conformers
and 20.12% of saved LoQI conformers passed. The prior implementation-level diversity qualification is a
separate concern and is not resolved by these structural checks.

The completed report and full protocol are in the benchmark repository at
`docs/generated_dataset_validation_results_2026-12-09.md` (updated December 13)
and `docs/generated_dataset_validation_protocol_v1.md`. The release locations in
`sources.json` contain the complete validation sidecars and molecular strata;
permanent public download links remain a publication task. Raw production output
counts and timing evidence remain in `../generation-production/`.

## Release sample

The planned full download contains 1,245,841,135 passing conformers across
1,740,174 structures. [Table S17](../../tables/release-status.tex) describes
the smaller download covering those same structures, the v3 Parquet archive
`chembl34-qwen-loqi-valid-10pct-plus-v3.zip` (46,147,617,067 bytes).
Its SHA-256 digest is
`6675c3d0222e69b322d39e166b58e7bc19749aa3d9f98e6b3068133f15274b1b`.
The [release summary](release-summary.json) includes descriptor quartiles,
median shapes and energies, paired energy statistics and the 85,311 structures
added to cover the eligible structures missing from the original draw.
The 600-structure diversity experiment in Table S16 uses a separate sample.

From this directory, reproduce the archived numbers with NumPy, pandas and
PyArrow using the extracted release directory as the argument.

```bash
python summarize_release.py /path/to/chembl34-qwen-loqi-valid-10pct-plus-v3 > reproduced.json
diff -u release-summary.json reproduced.json
```

Structure quartiles count each ligand ID once. The conformer medians pool
individual observations, excluding null energies only for energy summaries.
For the paired difference, take the median of the available energies for
each structure and generator, then compute Qwen minus LoQI for structures
with both medians. Each paired structure contributes once. Sampling counts
differ between sources. The targeted stereo review covers only the original
template discrepancies. The deposited summary contains aggregate values only.
