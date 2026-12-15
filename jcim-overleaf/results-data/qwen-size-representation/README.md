# Qwen size and representation comparison

Supporting Figure S8 compares four Qwen configurations. Panels A–C show
mean Best RMSD on PDBbind ref, mean MAT-R on PLINDER and pooled PLINDER
PoseBusters pass rates. Each of panels D and E shows 22 paired ligand
changes in MAT-R and pass rate. Panel D compares binned coordinates with FSQ
at 1.7B. Panel E compares 0.6B with 1.7B under FSQ. The original two-row
plots and the paired distance exports remain archived.

No conformers were generated, optimized, filtered or realigned for this manuscript addition.

## Exact models

| Key | Run |
|---|---|
| binned06 | `qwen_0p6b_v2_binned_pm12_step66057` |
| binned17 | `qwen_1p7b_v2_binned_pm12_step66057` |
| fsq06 | `qwen_0p6b_v2_fsq_step41054`, corrected export |
| fsq17 | `qwen_1p7b_v2_coordtoken_step41054` |

All four models use the v2 exports from the deduplicated, benchmark-filtered
collection. FSQ 1.7B is the primary model used elsewhere in the paper.

`sources.json` preserves upstream paths and hashes from the preview analysis;
its original scope string records that earlier preview stage.
`provenance.json` records the approved manuscript assets and archived inputs.
Training configuration snapshots and source hashes are in
`training-configurations.json`; generation metadata is archived separately.
Within each representation, the sizes share the data manifest and epoch plan.
Across representations, training exports and token exposure differ. These are
comparisons of trained configurations, not a pure causal ablation of encoding.
Executed exclusions and completed training records are archived in
`../../method-data/training-audit/`. Residual overlap, including tokenizer
development data, and the difference in export counts remain follow-ups.

## Evaluation and observations

CASF uses 1,044 ref identities at the fixed 1,000-candidate target after PB
filtering. All four configurations have measurable distances for every identity;
retained counts differ. PLINDER uses the same 22 molecules and 1,067 references
for each configuration. Its matching statistics use full supplied pools, with
PB measured separately. Matching averages weight each identity equally; the
displayed PB rate pools passes and supplied counts across molecules.

On ref, FSQ improves matching for 695/1,044 (66.6%) and 687/1,044 (65.8%)
identities at 0.6B and 1.7B. Scaling improves 527/1,044 (50.5%) for binned and
563/1,044 (53.9%) for FSQ. These percentages count strictly positive decreases in Best RMSD.

On PLINDER, the pooled FSQ PB pass rate increases from 82.7079% to 92.4773%.
Chloramphenicol and Staurosporine account for 86.0874% of the **net sum of
per-molecule percentage-point changes**, equivalently the net change in their
unweighted mean. This contribution is not a decomposition of the pooled rate.
The underlying values are in `validity-by-molecule.csv` and
`plinder-per-molecule.csv`.

Actinonin contributes to the mean PLINDER representation difference. Including
all molecules, binned-minus-FSQ mean MAT-R is 0.04314 Å at 0.6B and 0.03207 Å
at 1.7B; omitting Actinonin in a sensitivity calculation yields 0.01731 Å and
0.00506 Å. The manuscript figures retain all molecules. No uncertainty intervals
or claims of training-seed reproducibility are added by this comparison.

## Reproduce the artwork

Using the analysis repository's activated environment (pandas, NumPy,
Matplotlib), run:

```bash
python results-data/qwen-size-representation/build_figures.py
```

Run from `jcim-overleaf/`. The script reads the archived PLINDER and
PDBbind ref tables, checks the 12 aggregate values against the previous export
and writes `figures/figure-qwen-size-representation.*`. The approved preview
and rendered PNG match byte for byte. The PDF and SVG omit date metadata.
`provenance.json` retains the source and artwork hashes. Run
`python appendix-data/verify.py` to check the four model identities, the
ligand comparisons, the source hashes and the manuscript references.
