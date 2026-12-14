# Evaluation settings and reference matching

## Which settings can be verified?

| Evaluation | Evidence and scope |
| --- | --- |
| Benchmark validity | The [PoseBusters configuration](../training-audit/posebusters-config.json) matches the configuration in the benchmark repository at `bea53af52`, the Qwen v2 checkout at `15d57d207`, and the [archived torsion code](../../plinder22-data/independent-torsion/conformer_sets.py). The identity module uses InChI option `w`. No receptor is supplied. |
| Core and ref | The [1.7B FSQ submission](../../results-data/qwen-v2/submission.json) specifies the benchmark virtual environment and two PoseBusters workers per shard. The same setting occurs in all four v2 ref logs. The launcher `scripts/run_casf_batch_item.sh` specifies one energy thread. The two binned ref logs report RDKit 2026.03.5. The original ref runs differ in size upstream of the common 1,044-entry selection. |
| PLINDER | The [panel evaluator](../../results-data/plinder-energy/source-plinder-panel.py) uses one PoseBusters worker and one energy thread per molecule. The primary Qwen submission requests 16 workers for reference matching and 16 for the molecule-level jobs. The archived classical validity records include atom reordering. |
| Common-hydrogen energies | RDKit 2025.09.6 is recorded for [core](../../energy-data/provenance.json), [ref](../../results-data/core-ref-protocol/ref/provenance.json) and [Qwen](../../results-data/qwen-v2/calculation-provenance.json). The [PLINDER audit](../../results-data/plinder-energy/protocol-audit.json) uses saved energy measurements. |
| Production validation | [Execution receipts](../../results-data/production-validation/sources.json) specify RDKit 2026.03.5 and PoseBusters 0.6.5. The 16-check production profile excludes the energy ratio. |

The benchmark, ref protocol and PLINDER baseline environments inspected contained
RDKit 2026.03.5, 2025.09.6 and 2026.03.6, respectively. All three installed copies
of PoseBusters 0.6.5 had the same energy module hash. These environment inspections
cannot establish the exact version or any command-line overrides for each original
job. [Evidence](evidence.json) records the available log details and hashes.
The original validity decisions are preserved. Replaying post-filter coordinates
cannot recover rejected candidates.

PoseBusters 0.6.5 sets the ETKDGv3 random seed to 42 and uses random coordinates
in `modules/energy_ratio.py`. The module prepares hydrogens on a copy of the
candidate and compares its UFF energy to the mean UFF energy of 50 minimized
conformers generated from its InChI. The configured ratio cutoff is inclusive
at 100, with `inchi_strict=False`. These internal coordinates are never used
for the reported MMFF94s single points.

## Reference alignment checks

RDKit's default `GetBestRMS` settings in the inspected versions use
`maxMatches=1000000`, `symmetrizeConjugatedTerminalGroups=True` and
`numThreads=1`. The limit applies to candidate atom mappings per alignment.
All counts here concern matches to experimental references. The generation
pools at different budgets overlap, so a pair evaluated at both budgets
contributes twice. No counts are inferred for comparisons between generated
conformers during clustering.

[plinder.csv](plinder.csv) counts nonfinite values in the original reference
matrices. The ten main methods have 54 such pairs among 10,641,172. The three
additional Qwen variants have one among 3,178,831. Every row and column has a
finite minimum. Both MAT directions and both coverage directions at 0.5, 0.75
and 1.0 Å agree with the per-molecule paper records to within 1e-12. This
verifies aggregation from the original caches. Recomputing coordinates can
give slightly different distances. In particular, the benchmark evaluator
at `0cb55b191` copies each probe before alignment to avoid concurrent changes
to shared coordinates.

To verify from the original matrices, put the 13 files identified in
[matrices.json](matrices.json) in one directory. Use Python 3.13 with NumPy,
pandas and RDKit 2025.09.6. The core/ref replay reads the trusted benchmark
coordinate bundle and checks each input hash against its manifest. It uses
the exported ChEMBL3D pools, the saved post-filter generator SDFs and the
experimental MOL2 files. It does not repeat validity screening or clustering.

```bash
python check_plinder.py /path/to/matrices > plinder-check.csv
python replay_matches.py /path/to/paper-reproduction-2026-12-14 matches.csv
python check_replay.py matches.csv > replay-check.csv
```

[replay.csv](replay.csv) summarizes the comparison with the core and ref
per-entry results. The primary rows include both sampling targets and the
stored baseline. The Qwen rows add only the other three v2 checkpoints.
The strict rotor check uses the experimental structures with hydrogens removed
and compares against the common reference descriptors in the ChEMBL3D-PB
rows used for stratification. Method-specific generation metadata are excluded
from this comparison.

All 14,345,282 comparisons in the independent replay succeeded without the
index fallback. The main analysis accounted for 962,662 core and 10,552,087
ref comparisons. The additional Qwen models accounted for 2,830,533 ref
comparisons. All 27,030 pool counts agreed, including 53 empty pools. The
largest absolute discrepancy in a defined minimum was below 1e-12 Å. No
entry changed hit status at 0.5 or 0.75 Å. All 1,138 reference rotor counts
matched. These are replay findings. Original job logs do not contain individual
fallback counters.
