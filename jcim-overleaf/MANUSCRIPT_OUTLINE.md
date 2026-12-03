# JCIM manuscript outline

## Flexibility-adaptive production budget, 4 December 2026

The closing argument now has two linked decisions. The PLINDER-22 pharmacophore
experiment establishes a high-budget allocation plateau and shows that Qwen-heavy
mixtures retain more geometric breadth. The paper carries 90:10 forward as a
breadth-preserving operating point, without declaring it a unique optimum. A CASF ref
marginal-novelty analysis then determines the total attempted-slot budget as a function
of strict rotatable-bond count.

The central 75% rule gives 10 slots for 0--2 bonds, 90 for 3, 700 for 4, and a 1,000
cap for 5+. It reduces the attempted-slot workload by 52.47% on the ref composition.
Source controls are essential to the interpretation: LoQI stops earlier while producing
substantially fewer states, whereas the 90:10 mixture retains the Qwen state count at
the median. Main Table 6 reports the merged policy, and Supporting Tables S13--S14
report exact-count controls and population-target sensitivity. The conclusion is
therefore an operational schedule for generator-accessible
geometric novelty, not proof of complete physical-space saturation or a timing optimum.

## Closing experiment and conclusion, 20 November 2026

The Results now end with the ligand-led CDPKit allocation experiment. The
narrative follows the structural benchmark's complementary Qwen/LoQI behavior with a
target-independent production-policy question. Shared-ligand queries are primary because
they describe reusable arrangements that recur across poses of the same ligand;
individual-ligand queries corroborate that result, while interaction and shared-protein
queries are secondary binding-site evaluations. Main Figure 7 carries shared-ligand
coverage for Qwen, LoQI, 90:10, 75:25, 50:50, and minimized RDKit together with
allocation-level diversity. Table 5 gives the corresponding simple endpoint values.
The SI retains query scope, all families and recipes, validity attrition, paired contrasts,
query examples, and the complete requirement/radius grid.

The Conclusions state the robust result first: at 1,000 cached conformers, all three
displayed mixtures reach 93.4--93.7% shared-ligand coverage, versus 68.8% for the
stronger RDKit control. The mixtures are not reliably separated from one another.
Qwen-heavy allocations preserve more geometric breadth (273.6 clusters for 90:10 and
256.7 for 75:25, versus 220.5 for 50:50), while 50:50 gives equal source
representation. A fixed mixture is therefore reasonable, but no ratio is presented as a
unique optimum and no combined coverage/diversity or coverage/runtime score is defined.

## Verified CoordToken and Qwen training, 6 November 2026

The active Methods now distinguishes the filtered, two-epoch CoordToken checkpoint
(37e5aa88...) from the full-corpus model in the supplied CoordToken manuscript.
The four v2 Qwen models completed one epoch, verified by their final training audit
records. The executed core/PLINDER similarity screen and ref identity exclusions
are documented, including normalized keys, ECFP4 Tanimoto > 0.4, and removal counts.
The older step-64,000 model still requires its own provenance; neither its name nor
v2 records establish its training exclusions. Residual overlap, including tokenizer
development data, remains a follow-up.

Main Methods contains the short account; `training-appendix.tex` and new Table S8
contain architecture, schedules, source counts and completed exposure.
`evaluation-protocol-appendix.tex` records checks, alignment and unresolved historical
runtime settings. Both are included through `supporting-content.tex` in the main
review PDF and standalone SI. There are now eight supporting tables and six figures;
S1–S7 and all figures retain their numbering. Results are unchanged.

Evidence and the consolidated TODO list: `method-data/training-audit/README.md`.
The CoordToken citation is now populated from the supplied PDF; its permanent
public bibliographic record remains to be confirmed. This supersedes older notes
that the v2 exclusion definition or PLINDER training policy is wholly unspecified.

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


## Current ref panel: 1,044 crystals, 30 October 2026

The paper's ref panel is now the published `ref_dedup` cohort: one selected
crystal per stereochemical ligand identity, with 1,044 crystals and 1,042
ChEMBL parent compounds. Use “ref” in the manuscript, not “ref dedup” or a
sensitivity-set label. The frozen selection is independent of model outputs;
its seed, identity mapping and selection manifest are archived in
`results-data/ref-panel/`. This supersedes all 1,236-entry ref counts below.

Tables 1–3, S2/S3/S9, Figures 2–5/B1 and Supporting Figure S1 now use this
selection. Core and PLINDER data, including Table 4 and Figure 6, are unchanged.
The original Qwen 1.7B FSQ checkpoint remains in CASF comparisons. Table rankings
are recomputed from unrounded values and ChEMBL3D remains an unranked baseline.
Published common-protocol energies and exact sampling curves were imported;
no conformer generation, optimization, or alignment was rerun.

Recovery trends are similar, but the previously extreme ref LoQI mean energy
SD disappears after selection. The current Results uses Torsional Diffusion
and raw torsion as examples of high mean versus median energy spreads.
Ref energy totals are 734,206 finite of 734,207 retained conformers, with one
undefined FlowR energy and 42 empty method–entry outputs. Continuous count-target
metrics have 1,032–1,044 measurable entries; recovery uses all 1,044.

Reproduction and checks: `results-data/ref-panel/README.md`. Historical archives
and dated notes may retain the superseded denominator; they must not supply
current ref tables or figures. Figure 5 stays CASF-only.


## Additional Qwen run and molecule-level figure, 26 October 2026

Table 4 and S4 now add Qwen 0.6B CASF-dedup binned PM12 step64000 alongside
Qwen 1.7B FSQ step47023. Figure 6 follows Table 4 and connects molecule-level
MAT-R/P for the same eight methods as the approved tracking preview plus the
new Qwen run. It excludes the minimized variants as a display choice; both
remain in Table 4. The original ten-method PLINDER archive and other figures
and tables are unchanged. This supersedes blanket statements that no additional
Qwen result is included, but does not establish a leakage-free evaluation.

Table 4's renderer combines results-data/druglike_selected.csv with
plinder22-data/qwen-dedup/table-records.csv; do not overwrite the supplemental
records when refreshing the original panel. Its new values are COV-R 89.3%,
COV-P 31.8%, MAT-R 0.441 Å, MAT-P 1.113 Å, supplied N 997.8, and pooled PB 60.5%.
The new row does not alter the existing best/second-best highlights.
Figure 6 sources and the approved artwork are in plinder22-data/molecule-tracking/.
The executed training exclusion manifest, including the PLINDER policy, remains
outstanding. Different Qwen sizes and coordinate representations prevent
attributing the observed differences solely to training exclusions.


## Ten-method PLINDER comparison, 26 October 2026

Tables 1/2/4/S4 and Figures 1/5 now include RDKit minimized and torsion minimized.
Results and Discussion distinguish coverage from precision after minimization:
primary-cutoff coverage improves, tighter-cutoff coverage declines, and minimized
torsion leads precision with its reference-seeded qualification. Methods/S8
separate the paired PLINDER optimization from separately sampled CASF pools.
The PLINDER-first framing and approved wide tables remain unchanged. Earlier
raw-only/eight-method statements are superseded by this update.

## Completed core/ref figures, 26 October 2026

Figures 3 (diversity/energy), 4 (two targets), and B1 (sampling curves) now show
CASF core and ref in rows, preserving the approved style. Ref energy and sampling
results are fully calculated using the core protocol. Results emphasizes shared
energy-spread patterns, outlier sensitivity, and the dataset-dependent ordering
for 80% recovery. Methods, captions, and Supporting Table S9 cover both sets.
PLINDER remains the lead multiple-reference evaluation; its sampling budget
analysis remains excluded. This supersedes earlier core-only scope statements.
See [current inputs and reproduction](results-data/core-ref-protocol/README.md).

## Layout and size/flexibility scope, 22 October 2026

The author selected refined wide option A for all main tables. Table 3 retains
paired targets and excludes PLINDER. Table 4 separates reference agreement
from pool checks and leaves supplied counts unranked. Figure 5 now places
PLINDER, CASF core, and CASF ref in rows, with size and flexibility in columns.
PLINDER uses COV-R; CASF uses Hit. Energy and sampling figures remain core-only.
See [Figure 5 sources](results-data/size-flexibility/README.md).

## Current scope, 21 October 2026

This supersedes the earlier PLINDER-23 display instructions below.
Tables 1/2 keep wide PLINDER/core/ref sections; Table 3 remains CASF-only.
The PLINDER panel now has 22 molecules and 1,067 cleaned references; full-pool
cluster occupancy is available. Tables 2/4/S4 share one distance source.
Figure 1 combines PLINDER diversity/proximity, COV-R and COV-P. Figure 2
compares CASF core/ref diversity/proximity. Core energy, sampling and size
follow, using unchanged measurements. PLINDER SI and review candidates are
refreshed. Results describes trends, with PLINDER leading the abstract and
Introduction as well. Qwen remains the original checkpoint pending retraining.
See [current data and reproduction](plinder22-data/README.md).

## Current scope, 19 October 2026

PLINDER's multiple PDB-derived bound conformations now lead the framing.
CASF core94 and ref remain complementary single-reference evaluations.
This supersedes the core-first scope and ref-in-SI decisions below.

- Table 1: wide PLINDER/core/ref groups, each with cluster counts at 0.5/1.0 Å
  and largest-cluster fraction at 1.0 Å. Retained counts stay in source records.
- Table 2: the same groups, with COV-R at two cutoffs and MAT-R for PLINDER,
  and Hit at two cutoffs and Best RMSD for CASF.
- Table 3: CASF core/ref only; paired candidate-target rows under each method.
  PLINDER does not have the corresponding ChEMBL-count comparison.
- Existing table method orders, stored-baseline separation, and generated-only
  best/second-best emphasis are preserved. Figures and Table 4 remain unchanged.
- Results leads with the multiple-reference question, follows the existing
  diversity/recovery/energy/sampling/size/precision sequence, and describes trends
  without repeating table values. Existing CASF figures are explicitly core-only.

The integrated values are the approved previews archived in
`results-data/three-dataset-tables/`. They retain PLINDER-23, the old Qwen checkpoint,
and current filtering differences. PLINDER-22 and retrained results are pending.
The author's reported exclusion policy is core exact/similar removal at a 0.4
fingerprint-similarity cutoff and ref exact-match removal. These changes do not
retroactively describe the archived checkpoint.

The following sections record earlier decisions; the scope above takes precedence.

## Intended scope, 6 October 2026

The benchmark is intended to guide conformer-generator selection for
structure-based drug design broadly. Pharmacophore-conditioned generation is
one potential use of the proposed resource, not its principal organizing
purpose. Keep the distinction between aligned ligand-conformation coverage
and improvements in downstream docking, screening, or model training.

## Current author sequence, 5 October 2026

The working Markdown now governs the Introduction, Methods, Results, and
Discussion. It supersedes the older recovery-first ordering below. Results
builds from geometric variation to CASF single-reference recovery and the joint
diversity/recovery plot, followed by energy dispersion and larger candidate pools,
size and flexibility, PLINDER multiple-reference coverage and precision,
and the planned conformer resource. The softer opening establishes the
purpose of this progression before introducing Table 1.

- Main Methods: scientific procedures; dataset diagram and generator summary
  are now Supporting Figure S1 and Table S8.
- Results: ChEMBL-count diversity (Table 1), recovery (Table 2), joint plot
  (Figure 1), energy dispersion (Figure 2), two-target recovery/diversity
  (Table 3 and Figure 3), size/flexibility (Figure 4), multiple references
  (Table 4 and threshold-dependent coverage/precision in Figure 5).
  Table 1 compares 0.5 and 1.0 Å cluster counts and largest-cluster occupancy
  at 1.0 Å, ordered by increasing 0.5 Å count with the stored reference last.
  Table 2 reports Hit@0.5, Hit@0.75, and Best RMSD (mean of per-entry minima),
  ordered by decreasing RMSD with the stored reference separate and last.
  Figure 1 plots 0.5 Å cluster count against Best RMSD; lower right is favorable.
  Table 3 places 1,000 candidates left and ChEMBL-count right, reporting Best
  RMSD, Hit@0.75, and 0.5 Å clusters in both groups. Order by decreasing
  1,000-candidate Best RMSD with ChEMBL3D-PB separate and last. Figure 3
  follows this order and compares Hit@0.75 and cluster count at 0.5 Å.
- Dataset plans remain in prose; the unfinished release checklist (former Table 5) is removed.
- Supporting Information: S1–S7 retain the earlier analyses and Plinder-23
  selection account; S8 describes generators and S9 reports energy summaries.
- Discussion: transferred working prose; Conclusions still pending.

Energy results use a common-hydrogen MMFF94s single-point calculation without coordinate optimization on the archived
ChEMBL-count ensembles. The cleaned Qwen evaluation and dataset release are pending.
Main figures are descriptive and show no uncertainty intervals. The author-requested
combined sampling Figure B1 follows Figure 3: panel A shows Hit@0.75 without uncertainty shading on a 50–95% axis;
both budget axes are linear. Panel B shows the 80% expected-recovery
threshold. Both panels display Qwen, LoQI, FlowR, and NExT-Mol only. Archived
interval calculations and older display designs remain evidence, not the
current presentation. See RESULTS_NOTES.md and `results-data/`.

## Earlier outline (28 September 2026)


Updated 28 September 2026 following the author's scope decision.

## Governing question and contribution

Which evaluated generators recover bioactive conformations under the validity
and sampling constraints defined in this study? A recovered core ligand has
at least one conformer with the requested identity that passes PoseBusters and
matches the bound geometry at **0.75 Å**. Compare the ChEMBL-count and
1,000-candidate targets, both defined before filtering, and report retained
counts. Diversity is an explanatory descriptor, not an invented pass criterion.

The main advantage relative to McNutt et al. (JCIM 2023) is breadth of evaluated
generators: four classical pipelines and six learned generators, plus the stored
ChEMBL3D-PB ensemble. Their main comparison used RDKit and DMCG to study ensemble
construction and downstream applications. Our comparison focuses on generator
selection against structural criteria; it does not demonstrate better docking
or screening. Do not describe the four classical variants as four independent
algorithm families, claim an exhaustive benchmark, or claim priority.

The biologist's HTML report remains the interpretive guide. Corrected archived
data supply the numbers. The current author instruction takes precedence over
the report's proposed threshold, training, energy, and random-K experiments.

## Scope

- **Core94 is the main CASF cohort.** Ref results remain in SI.
- **0.75 Å is the primary recovery/coverage cutoff.** The author's 6 October
  revision adds Hit@0.5 to Table 2, replacing the saturated Hit@2.0 column.
  Keep 0.5/1.0 Å clustering radii distinct
  from these recovery cutoffs.
- Qwen 1.7B FSQ step47023 remains the main Qwen representative. Explain its
  selection and avoid universal-winner claims from a selected checkpoint panel.
- The 23-molecule multi-reference panel remains exploratory. Its supplied pools
  do not share a common PB filter or RMSD-failure convention.
- Do not add energy windows, random-K curves, training ablations, or downstream
  claims without new author direction and corresponding evidence.

## Narrative

1. Introduction: practical conformer-selection problem; precise relation to the
   prior JCIM study; diverse available methods; our common structural criteria;
   broader method panel; secondary multi-reference evaluation.
2. Methods: identity, datasets, generator configurations, candidate targets,
   validity checks, recovery at 0.75 Å, clustering, and uncertainty.
3. Results: core recovery and retained ensembles; diversity versus recovery;
   core chemistry-specific successes/failures; exploratory multi-reference
   coverage and concentration. Describe small differences and sparse strata
   proportionally to their uncertainty.
4. Discussion and Conclusions remain to be drafted. Connect each observation
   to generator selection under the tested constraints, preserving limitations
   on overlap, checkpoint selection, retained budget, and reference completeness.
5. Title, abstract, and author/end matter still require completion.

## Main displays

- Table 1: all ten pipelines, core recovery and mean retained counts at both
  targets, plus the single stored ChEMBL3D-PB comparison.
- Figure 1: a compact combined core recovery plot at 0.75 Å, connecting
  ChEMBL-count and 1,000-candidate endpoints for each method. No second panel;
  retained counts remain in Table 1.
- Figure 2: core diversity versus recovery for the full panel, at one clustering radius.
- Figure 3: core size/flexibility heatmaps for the full panel. Cells show exact
  recovered/total counts; the smallest groups are explicitly marked.
- Table 2: exploratory multi-reference supplied counts, COV-R, COV-P, and separate PB.
- Figure 4: multi-reference coverage/precision intervals and paired molecules,
  with coincident points counted explicitly.

## Supporting Information

- Table S1: core mean minimum and mean ensemble median RMSD.
- Table S2: ref recovery and retained counts at both targets, at 0.75 Å.
- Table S3: selected-method size-stratum values in core and ref.
- Table S4: exploratory multi-reference matching distances.

Provenance and training overlap remain unresolved author items in METHODS_NOTES.md.
Do not compile or refresh manuscript previews during ordinary source revisions.
