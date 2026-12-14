# Generation cost and dataset construction evidence

Used by `production-appendix.tex`, the closing Results, and the short runtime paragraph.
These records describe production separately from the benchmark conformer caches.
They do not replace any benchmark measurement.

## Timing figure

Rebuild from this directory with `python render.py` (Matplotlib required).
`runtime-values.json` holds unrounded B200 GPU-hours per million attempts.
Each timing used four GPUs:

- Qwen reference: 6,607.735832598992 s / 1,000,000 attempts.
- Qwen optimized: 471.8139554479858 s + 14.576675746997353 s preparation / 1,000,000 attempts.
- LoQI reference: 2,186 s / 200,000 attempts; multiply cost by five for the plotted estimate.
- LoQI optimized: 572 s allocation / 1,000,000 attempts.

Reference LoQI already included graph-preparation reuse and batch tuning. It is not
an untouched upstream default. Qwen uses recorded run/preparation timing; LoQI uses
allocation timing. These are not a controlled cross-model efficiency comparison.
The technical source reports retain additional runs; they are evidence records,
not additional manuscript experiments.

## Production and interpretation

`qwen_campaign_complete.json` and `loqi_observed_statistics.json` support output
counts and allocated compute. Total saved outputs: 1,387,930,756. Combined terminal
attempts: 1,399,431,165. These are pre-validation saved-output counts. Completed full-population structural
validation and passing counts are archived in `../production-validation/`.
Production uses one LoQI attempt per ten Qwen attempts, labeled nominal 90:10 in
main text. The exact budget table is in the SI. The evaluated CASF schedule remains
10/90/700/1,000 total slots; it must not be described as the executed schedule.

The [ChEMBL 34 selection records](chembl34-index/README.md) document the
parent filters, assignment of unspecified stereochemistry, both deduplication
steps and final vocabulary check. The final check excluded 5,314 structures
with unsupported stereo tokens and two with a ring-closure token. This corrects
the attribution of all 5,316 exclusions to stereo in the original reports.

Both generators used the following input index SHA-256
`dad7e67a62745b71065a9881614f860183be072d04b0ab54d80d90c11c54f91e`.
The technical appendices preserve environment, source/checkpoint, seed, sampler,
arithmetic, output formats, and current quality limitations. The narrative report
statement that no reference LoQI million run existed is scoped to its timing
comparison; earlier resumed production records are not used as a clean timing point.

## Outstanding release work

- Structural validation is complete, including the large-molecule LoQI subset.
  Its low validity is reported in `../production-validation/`. Implementation-level
  diversity qualification remains distinct from the structural-validity assessment.
- Publish the immutable index, output data, readers, source capsule and checksums.
  Both LoQI components now have completed validation releases, identified in
  `../production-validation/sources.json`; these original generation receipts
  are not the current validation-status record.

`source-manifest.json` records absolute source paths and SHA-256 digests for every
copied record. The files are archived verbatim; historical text in them is provenance,
not manuscript prose. The compiled appendix includes only the current study details.
