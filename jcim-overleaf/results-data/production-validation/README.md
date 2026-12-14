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
Their valid-conformer counts can be added; the number of distinct molecules with
at least one valid conformer across either source requires a separate keyed join
which is now reported in [the ensemble comparisons](../ensemble-comparisons/README.md). Passing counts do not imply geometrically unique conformers.

The common profile tests identity, stereochemistry, and local geometry. Energy,
ensemble diversity, and experimental-conformation recovery are outside its scope.
The large-molecule LoQI subset's 20.12% validity is an observed result, not a
pending validation. The prior implementation-level diversity qualification is a
separate concern and is not resolved by these structural checks.

The completed report and full protocol are in the benchmark repository at
`docs/generated_dataset_validation_results_2026-12-09.md` (updated December 13)
and `docs/generated_dataset_validation_protocol_v1.md`. The release locations in
`sources.json` contain the complete validation sidecars and molecular strata;
permanent public download links remain a publication task. Raw production output
counts and timing evidence remain in `../generation-production/`.
