# Evidence for the revised Results

The archived source measurements are unchanged. These analyses use saved pools
and completed validation records. They involve no new generation, training or
validation runs.

## Reproduction from the paper repository

From `jcim-overleaf/` run

```sh
python results-data/ensemble-comparisons/compare.py
python results-data/ensemble-comparisons/render.py
python appendix-data/verify.py
```

The calculations used NumPy 2.2.6, pandas 2.3.3, SciPy 1.15.3 and Matplotlib 3.10.9.
The results use Qwen 1.7B FSQ at step 41054. The figure numbers below refer to
the revised Results.

| Display | Evidence |
| --- | --- |
| Figure 1 | Fixed-target PDBbind ref rows of `../three-dataset-tables/table3.csv`, with the existing method colors. |
| Figure 2A–B | The 22 points in `../diversity-combined/casf-points.csv` use each ligand's ChEMBL3D count as the candidate target. Only the label positions are specified by hand. |
| Figure 2C–D | `../../sampling-data/` for core and `../core-ref-protocol/ref/` for ref. Each curve uses all 63 archived budgets. The horizontal references use the stored ensembles. |
| Figure 3 | Original size and flexibility heatmaps from `../size-flexibility/figure5-strata.csv`. The generated pools have a 1,000-candidate target. ChEMBL3D-PB uses the stored counts. |
| Table 1 | Means in `../druglike_means.csv` and totals in `../druglike_selected.csv`. PoseBusters failures equal the sum of supplied counts minus passing counts. |
| Figure 4A | `../diversity-combined/plinder-points.csv` gives mean cluster counts and MAT-R across 22 molecules for all ten generators. |
| Figure 4B–C | `../plinder-sampling/plinder-curves.csv` uses supplied ensembles and caps sampling at each available count. |
| Figures 5 and 6 | Existing conformational landscapes and pharmacophore allocation artwork, unchanged. |
| Figure 7 | Exact bond groups from `../casf-saturation-policy/policy-summary.csv` and paired changes by tier from `contrasts.csv`. |
| Table 2 | `schedule.csv` reports the expected percentage of ref entries recovered at each RMSD cutoff. The last row applies the production quotas to the same benchmark pools. |
| Table 3 | `production.csv` combines the three archived production summaries with `production-overlap.csv` to count distinct ligand identifiers covered by either generator. |

## Exploratory comparisons

`compare.py` checks the full-pool hit indicators against the independent ref
entry table and both sources' passing counts against the novelty analysis.
The growth contrast uses available candidate counts as in Figure 2. The schedule
comparison counts every unsuccessful or unfilled attempt as a miss out of 1,000
slots per source. Uniform sampling within each source gives the exact expected
hit probability under the requested quotas. This averages over possible orders
independently of the order used to estimate marginal novelty. The tiered
and nearly even schedules use identical generator totals. The benchmark used
to derive the schedule is also used to evaluate it.

`contrasts.csv` contains percentage estimates and paired differences in
percentage points. For the final row the two estimates are gains from 10
to 1,000 candidates. The structural intervals use 20,000 paired bootstrap
resamples with seed 20261214, conditional on the recorded pools. The
pharmacophore experiment retains its original resampling method.

## Optional extraction from original archives

The compact hit counts and joint validation counts are sufficient to repeat
the analysis. To rebuild these two inputs with the original archives mounted,
run

```sh
python results-data/ensemble-comparisons/extract.py /path/to/ref_protocol/ref/candidate_rmsds.npz
```

The LoQI input comes from the ref protocol archive. Qwen distances are already
in `../qwen-v2/ref/`. Production statistics are the three molecule-level
Parquet tables beside the summaries identified in `../production-validation/sources.json`.
The extraction verifies identities, totals, atom counts, attempt ratios and
the common validation profile before computing joint counts. SHA-256 digests
of the four external inputs are in `external-inputs.json`. No individual
production identifiers are included here.
