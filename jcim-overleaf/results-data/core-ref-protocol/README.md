# Completed core/ref energy and sampling figures

## Current sampling display

Figure 3 shows PLINDER COV-R, CASF core recovery and PDBbind ref recovery at
0.75 Å. Figure 3 and the archived PLINDER MAT-R curve use the same
[sampling renderer](../plinder-sampling/render.py).
The entry-specific targets in Table 2 are separate from the fixed budgets in
Figure 3. `chembl-candidate-counts.csv` archives all 94/1,044
entry counts; `chembl-count-provenance.json` identifies the source mappings
and hashes. Horizontal dashed lines retain stored ChEMBL3D-PB recovery.
The 80% threshold frontiers remain archived but are not presented.


## Primary Qwen checkpoint update, 4 November 2026

All current primary Qwen results use `qwen_1p7b_v2_coordtoken_step41054`, displayed
as **Qwen 1.7B FSQ**. It replaces step47023 in core94, ref1044 and PLINDER22;
the separate Qwen 0.6B CASF-dedup result remains. Tables 1–4, S1–S4/S8/S9,
Figures 1–6/B1 and the optional review figures use the new values. Rankings
exclude the stored ChEMBL3D baseline as before. LoQI now leads PLINDER COV-R
at 0.75 Å; Qwen retains the lowest MAT-R. Training exclusions still require
an executed manifest and must not be inferred from the run name.

Energy and sampling were not published for this checkpoint, so they were measured
from its saved PB-passing conformers under the existing paper protocols. No
coordinate optimization or validity replay was performed. The current energy
totals are 78,058/78,058 core and 734,951/734,952 ref; the one undefined ref
energy is still FlowR's. Ref has 43 empty method–entry energy pools.

See `results-data/qwen-v2/README.md` for exact source identities, reproduction
and validation. This update supersedes older checkpoint statements below;
dated records retain their original lineage. Do not restore old Qwen values
by rerunning a historical exporter.


This archive supplies Figures 3, 4, and B1 and Supporting Table S9, integrated
on 26 October 2026 from the approved completed previews. Figure colors, method
orders, paired dataset layout, and scales are preserved; review-only
preview subtitles are removed. The 30 October update replaces all ref inputs with the published 1,044-crystal
selection; current selection provenance is in `../ref-panel/`. Tables 1–3 are
updated consistently; Table 4 remains unchanged.

## Reproduction

From the paper repository, with NumPy, pandas, and Matplotlib installed:

```bash
python jcim-overleaf/results-data/core-ref-protocol/build_figures.py
python jcim-overleaf/results-data/core-ref-protocol/build_energy_table.py
```

These commands render only the figure artwork and S9 source, not the manuscript.
The three figures retain their existing PDF/PNG/SVG filenames under `figures/`.
The renderer reads only files in the paper repository. No database access,
force-field calculation, new sampling, or network access is needed to render.
`provenance.json` records the manuscript-relative input paths and SHA-256 hashes.
`approved-preview-provenance.json` retains the original preview input hashes,
including the independently checked original public-dashboard database hash.
The current selected-cohort database hash is in `../ref-panel/provenance.json`.

## Inputs and calculation lineage

- Core energies: `../../energy-data/summary.csv` and `protocol.json`.
- Core curves: `../../sampling-data/`, including display order and palette.
- Two-target endpoints: `../three-dataset-tables/table3.csv` for both datasets.
- Ref energy summaries and per-entry audit: `ref/summary.csv` and
  `ref/per_molecule.csv`; the latter retains the failed-energy count.
- Ref curves, 80% frontier, and stored-ensemble comparison: `ref/recovery_curves.csv`,
  `ref/recovery80_frontier.csv`, and `ref/reference.json`.
- Ref full-pool endpoints independently checked against the published database:
  `ref/full-pool-endpoints.csv`.
- Calculation settings and original source hashes: `ref/provenance.json`.

The completed calculation code and results were committed in benchmark commit
[`5090d110671731fefbe31c81fb65258c178e6304`](https://github.com/YerevaNN/casf-benchmark/commit/5090d110671731fefbe31c81fb65258c178e6304).
The calculation is implemented in `docs/ref_protocol_analysis/calculate.py` and
`src/casf_benchmark/analysis/common_protocol.py` in that repository. The
[public data release](https://github.com/YerevaNN/casf-benchmark/releases/tag/dashboard-data-ref-protocol-v1)
includes `core-ref-protocol-results.tar.gz` with the full per-conformer results,
candidate distances, audit records, and core inputs. Those large files are not
duplicated in the paper repository. The dashboard SQLite SHA-256 used for the
independent endpoint checks is
`626ac32e96a302bfb0e8c6c9c49a9f529c023366ac193b5805b5892cd84be804`.

All panels retain Qwen 1.7B FSQ step47023. These are not retrained-model results.

## Protocol and completeness

Both datasets use RDKit 2025.09.6 and MMFF94s, removal and rebuilding of hydrogens
with assigned coordinates, no coordinate optimization, nonbonded threshold 100,
and ignored interfragment interactions. Population energy SD uses `ddof=0`.
Heavy-atom coordinates are preserved to 1e-10 Å. Energy figures pair cluster means
and median energy SD on the same measurable entries for each method.

Saved PoseBusters membership is preserved. The ref stored comparison was
reconstructed from the original stereochemically matched coordinates; archived
energies verified conformer identity and order. Six filtered entries used uniquely
matched ordered energy records to recover the original retained subset. Replaying
the stochastic PoseBusters energy test can change that subset and was not used
for the final energy pools. All energies shown here are newly evaluated under
the common protocol, rather than copied from those identity-check records.

Core has 77,986 finite energies and three empty method–entry outputs. Ref has
734,206 finite energies out of 734,207 retained conformers and 42 empty outputs.
The one undefined ref energy is in FlowR entry `2qm9_2qm9_conf0`; it is omitted
from its ensemble's energy moments and counted explicitly. Finite outliers,
remain in the summaries. The extreme LoQI mean SD from the older ref panel
does not occur in the selected panel. Scientific notation
in S9 shortens the printed value without changing the calculation.

Sampling uses exact uniform subsets of the saved pre-PoseBusters candidate pools,
with rejected candidates consuming budget and empty retained pools contributing
zero recovery. Budgets are capped at available candidate counts. Each dataset
uses all its entries with equal weight: 94 core or 1,044 ref. There are 63 distinct
budgets from 10 to 1,000; the frontier inverts expected recovery over observed RMSD
values. Confidence intervals from 2,000 paired bootstrap resamples (seed 20261006)
are archived but not drawn. The ref curves use the selected crystals from the same saved candidate pools.
Their full-pool endpoints agree
with the published database; the core protocol reproduces archived curves and
intervals within 1e-14 in the upstream parity audit.

Current ref figure values are checked against the published selected-cohort
rows and archived per-entry values; core retains its previously approved values. S9 core
values retain their prior rounding; ref rows are aggregated from the archived
per-entry results. Source citation/cross-reference checks accompany the edit.
No local manuscript compilation is performed; Overleaf is the review target.
