# Current Supporting Information

Both the combined manuscript and standalone Supporting Information include
`supporting-content.tex`. It contains eight numbered sections with a short contents
list: evaluation panels; generators and training; evaluation procedures; structural
analyses; Qwen size/representation; pharmacophore allocation; sampling budgets;
and dataset construction/runtime.

## Display inventory

There are 16 supporting tables: selection counts; three PLINDER selection/statistics/
identity tables; generators; Qwen training; retained ensemble sizes; energy;
four pharmacophore tables (scope, complete endpoint, validity, paired contrasts);
three sampling-budget tables (policy, source controls, sensitivity); and production.

| Figure | Content |
| --- | --- |
| S1 | CASF recoveries gained and lost relative to ChEMBL3D-PB |
| S2 | CASF joint size/flexibility composition |
| S3 | PLINDER molecule-level coverage and precision |
| S4 | PLINDER molecule-level MAT-R/P trajectories |
| S5 | PLINDER matching-threshold sensitivity |
| S6 | Acetazolamide torsional organization |
| S7 | Aggregate Qwen size/representation comparison |
| S8 | Molecule-level Qwen size/representation changes |
| S9 | PLINDER validity by molecule and Qwen configuration |
| S10 | Four pharmacophore query constructions |
| S11 | All-family pharmacophore coverage curves |
| S12 | Qwen–LoQI differences across the query-condition grid |

The dataset overview diagram, compact duplicate pharmacophore table, and runtime
bar chart are excluded from both documents. Their assets remain archived. The complete
endpoint table and the numerical timing account retain their scientific evidence.

## Source and metric scope

CASF gain/loss counts compare the fixed 1,000-candidate pools after PoseBusters
with the unchanged ChEMBL3D-PB baseline. Missing hits count as misses; all 94/1,044
identities remain in the denominator. The composition figure uses the same reference
descriptors as the main size/flexibility analysis. PLINDER coverage uses RMSD <= 0.75 Å
and full supplied pools; validity is assessed separately. Heatmap labels round to
whole percentages, while calculations retain full precision.

The PLINDER torsion rows use `torsion_independent_raw_druglike` and
`torsion_independent_minimized_druglike`. Primary Qwen is
`qwen_1p7b_v2_coordtoken_step41054`. Four-model metadata are archived with the
size/representation comparison. Scientific metrics, missing-data rules, and
qualifications are documented in the SI; table formatting is in
`presentation-conventions.md`.

Source-specific corpus preparation details are retained in
`../method-data/training-audit/corpus-preparation-details.md`; output-format notes
are in `../results-data/generation-production/output-format-notes.md`.

## Validation and reproduction

From `jcim-overleaf/`, run:

```bash
python appendix-data/verify.py
```

This validates source/artwork hashes, retained counts, current PLINDER and Qwen
identities, selection/training records, and the inclusion order of all 16 tables
and 12 figures. `build.py` rebuilds the four figures sourced in this directory
(gain/loss, composition, coverage, and validity) and the retained-count table.
Other figures retain their own archived renderers. `provenance.json` records the
inputs and outputs belonging to this directory. No new conformer generation,
optimization, filtering, or alignment is involved in reorganizing the appendix.
