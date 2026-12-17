# PLINDER and production displays

From the jcim-overleaf directory, run the following commands to reproduce
the tables and Figures 7 and S8 from the archived measurements. The display scripts
were checked with NumPy 2.2.6, pandas 2.3.3 and Matplotlib 3.10.9.

    python results-data/library-design/archive_inputs.py
    python results-data/three-dataset-tables/build_tables.py
    python results-data/library-design/tables.py
    python results-data/library-design/figure7.py
    python results-data/library-design/render_budgets.py
    python appendix-data/verify.py

- **Table 1 and Table S9** use the 22 PLINDER ligands. The script checks
  druglike_selected.csv and druglike_means.csv against plinder-energy and
  three-dataset-tables. The Qwen model is 1.7B FSQ at step 41,054. FlowR has
  22 ligands for geometric measures and 21 with defined energy dispersion.
- **Table 2** uses the two recovery rates per generator in
  [table3.csv](../three-dataset-tables/table3.csv). Gains are differences in
  percentage points calculated before rounding. The stored ensemble has one
  value per panel. The three-dataset renderer writes Table S7 from table3.csv
  and Table S8 from table1.csv and table2.csv.
- **Table 3** uses the [production validation summaries](../production-validation/README.md)
  and data/production-overlap.csv. The eight rows partition the shared structure
  identifiers by atom count and whether each source supplied any passing geometry.
  A structure with passing outputs from both sources contributes once to the union.
- **Figure 7** uses the [PDBbind ref measurements](../casf-saturation-policy/README.md).
  The renderer computes the first sustained 75% crossing separately for each
  strict rotatable-bond count using the 9:1 mixture. It assigns the cap to
  unresolved groups. Panel C compares cluster counts at these budgets with
  those at 1,000 attempts in the same 9:1 sequences. It reports both the
  ratio of sums and the mean of the per-ligand ratios.
- **Figures S7 and S8 and Table S16** use the saved per-structure counts in data/figure-7.csv.
  There are 100 structures in each flexibility group, including structures with no
  passing output. Retention uses the original cluster assignments. Counts and
  generator membership use new clusters formed after filtering. The caption is
  in [production-clusters.tex](../../figures/supporting/production-clusters.tex). The production budgets come
  from [Table S6](../../tables/production-accounting.tex). For four rotatable
  bonds, the [production plan](https://github.com/YerevaNN/casf-benchmark/blob/3fb34c1c2ba1d163f20be04ed85e799b1b7bdbbe/src/casf_benchmark/final_generation/campaign.py#L19)
  specified 800 Qwen attempts. This number also appears in the earlier
  75:25 analysis in section 24.3 of the [study history](../../../docs/conformer-budget-and-geometric-saturation-study-history.md).
  The later 9:1 benchmark selected 700 attempts across both sources.

## Optional checks against the original production releases

The releases listed in ../production-validation/sources.json are needed only for
the extraction steps. Their structure summary hashes are in
data/production-sources.json. The original extraction used PyArrow and RDKit
2026.03.5. Use an empty directory for the temporary coordinate cache.

    export AUDIT_CACHE="$(mktemp -d)"
    python results-data/library-design/production_sample.py
    python results-data/library-design/production_clusters.py
    python results-data/library-design/check_production.py

The first script matches the structures, records the overlap, exports
[data/qwen-validity-by-size.csv](data/qwen-validity-by-size.csv) for Table S15, and selects the
sample using seed 20261215. The second computes cluster counts from the saved
coordinates. The last checks one structure per group by direct pairwise alignment.
