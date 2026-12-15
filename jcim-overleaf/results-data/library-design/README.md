# Conformer library paper

The figures and tables use the primary Qwen 1.7B FSQ model at step 41,054.
The manuscript calls the frozen PDBbind v2020 refined subset “ref”.
ChEMBL3D is the stored comparison ensemble. The new library uses ChEMBL
release 34 as the source of structures.

## Reproduce the displays

Run these commands from the jcim-overleaf directory. The scripts read the
archived measurements and overwrite only their derived tables, figure PDFs
and calculation outputs. The tested environment used NumPy 2.2.6, SciPy
1.15.3, pandas 2.3.3 and Matplotlib 3.10.9 with DejaVu Sans.

    python results-data/ensemble-comparisons/compare.py
    python results-data/library-design/archive_inputs.py
    python results-data/library-design/figures.py
    python results-data/library-design/tables.py
    python results-data/library-design/figure7.py
    python appendix-data/verify.py

The figure captions are editable in figures/figure-1.tex through figure-7.tex.
Supporting Tables S9–S12 and S22 use the same data as the main displays.

| Display | Measurements and computation |
| --- | --- |
| Table 1 and Figure 1 | The inputs combine druglike_selected.csv, druglike_means.csv, plinder-energy/summary.csv and three-dataset-tables. The energy column uses the median within-ligand SD among passing conformers. |
| Figure 2 | Pairs use the same ligand identities for Qwen and LoQI. The overlap pools the 1,067 indexed references in plinder-sampling/plinder-reference-hit-counts.csv. |
| Figure 3 | The 63 budgets come from plinder-sampling, sampling-data and core-ref-protocol/ref. The stored ensembles retain their original candidate counts. |
| Figure 4 | For each reference, archive_inputs.py takes the complement of the product of the two hypergeometric no-hit probabilities. The paired interval resamples 22 ligands ordered by name with seed 20261214. The other panels draw on cdpkit-pharmacophore-mixture and use distinct caches and validity criteria. |
| Figure 5 and Figure S7 | Both heatmaps use size-flexibility/figure5-strata.csv. |
| Figure 6 and Table 2 | The stopping rule uses casf-saturation-policy. The paired comparisons use the ref candidate distances from qwen-v2 and the archived LoQI hit counts. The nearly even comparator averages assignment of 470 or 480 attempts to match both generator totals. |
| Table 3 | The table uses the union of unique structure identifiers with passing conformers. The joint counts and the two sources' production-validation summaries independently reproduce the combined totals. |
| Figure 7 and Table S22 | The 600 structures in data/figure-7.csv include all nine with zero passing conformers. Each group has 100 structures, with 20 sampled per heavy-atom rank block. Analyze groups separately. |

## Optional extraction from the original releases

The archived inputs above suffice to regenerate the paper. Repeating extraction
also requires the original files referenced by production-validation/sources.json,
the ref distance archive, PyArrow and RDKit. The archived external-inputs.json
in ensemble-comparisons gives the checksums for the distance archive and the
three structure-level production summaries. Use an empty local directory for
AUDIT_CACHE. The coordinate cache and generation releases remain outside Git.

    python results-data/ensemble-comparisons/extract.py /path/to/ref_protocol/ref/candidate_rmsds.npz
    export AUDIT_CACHE="$(mktemp -d)"
    python results-data/library-design/production_sample.py
    python results-data/library-design/production_clusters.py
    python results-data/library-design/check_production.py

The sample uses seed 20261215 and the original validation flags. Clustering
uses RDKit 2026.03.5. The independent check evaluates one structure per group
by direct pairwise alignment. Run the display commands again after extraction.
