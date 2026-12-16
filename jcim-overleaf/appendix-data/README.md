# Current Supporting Information

Both the combined manuscript and standalone Supporting Information include
`supporting-content.tex`. It contains eight numbered sections with a short contents
list: evaluation panels; generators and training; evaluation procedures; structural
analyses; Qwen size/representation; pharmacophore allocation; sampling budgets;
and dataset construction/runtime.

## Display inventory

Tables S1–S6 cover selection, ligand identities, generators and Qwen training.
Table S7 pairs both candidate targets, Table S8 gives secondary core/ref
measures and Table S9 covers PLINDER. The [energy summaries](../results-data/energy-summary.csv)
are companion data. Tables S10–S13 cover the pharmacophore analysis. Tables S14–S16
describe sampling budgets, and Tables S17–S19 cover production and validation.
Table S20 summarizes the [10% ChEMBL34 release](../results-data/production-validation/README.md#release-sample).

| Figure | Content |
| --- | --- |
| S1 | [CASF core and PDBbind ref cluster counts and energy dispersion](../results-data/plinder-energy/README.md) |
| S2 | Core/ref recoveries gained and lost relative to ChEMBL3D-PB |
| S3 | Paired Qwen and LoQI coverage and precision on PLINDER |
| S4 | PLINDER matching-threshold sensitivity |
| S5 | PLINDER PoseBusters pass rates for the ten generators |
| S6 | [Qwen matching and validity across models and PLINDER ligands](../results-data/qwen-size-representation/README.md) |
| S7 | Qwen–LoQI differences across the query-condition grid |
| S8 | Cluster retention and source contributions in the ChEMBL34 sample |

The [PLINDER MAT-R curves](../results-data/plinder-sampling/plinder-curves.csv),
[joint size and flexibility counts](cohort-composition.csv) and
[coverage curves for all four query families](../figures/supporting/cdpkit-all-family-coverage.pdf)
remain archived. The Results section reports the MAT-R comparison at 10 and 1,000 conformers.
Main Figure 4 reports group sizes, and Table S11 compares all four families at 1,000 conformers.

The dataset overview diagram, compact duplicate pharmacophore table, and runtime
bar chart are excluded from both documents. Their assets remain archived. The complete
endpoint table and the numerical timing account retain their scientific evidence.

## Source and metric scope

CASF gain/loss counts compare the fixed 1,000-candidate pools after PoseBusters
with the unchanged ChEMBL3D-PB baseline. Missing hits count as misses; all 94/1,044
identities remain in the denominator. The archived composition figure uses the same reference
descriptors as the main size/flexibility analysis. Figure S3 compares unrounded
coverage and precision at RMSD ≤ 0.75 Å in the full supplied pools. Panel B shows
the two largest absolute Qwen–LoQI coverage differences. The complete results
for all ten generators remain in [plinder-by-molecule.csv](plinder-by-molecule.csv).
Figure S5 shows PoseBusters pass rates for all 22 ligands in Table 1 generator
order. Darker cells indicate lower pass rates. A value of 100 means every
conformer passed. Intermediate percentages are rounded to one decimal place.
Figure S6 pairs changes in MAT-R with changes in the pass rate for all 22 ligands.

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
python results-data/three-dataset-tables/build_tables.py
python results-data/core-ref-protocol/build_energy_table.py
python appendix-data/verify.py
```

This validates source/artwork hashes, retained counts, current PLINDER and Qwen
identities, selection/training records, and the inclusion order of all 20 tables
and 8 figures. `build.py` rebuilds the four figures sourced in this directory
(gain/loss, archived composition, coverage and validity).
Other figures retain their own archived renderers. `provenance.json` records the
inputs and outputs belonging to this directory. No new conformer generation,
optimization, filtering, or alignment is involved in reorganizing the appendix.
