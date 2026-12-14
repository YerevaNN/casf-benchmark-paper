## Completed production structural validation

The complete Qwen campaign and both LoQI components have been evaluated with the
same 16-check profile (energy ratio excluded): 1,125,474,049 Qwen and 120,367,086
LoQI passing conformers. Do not restore statements that production validity is
pending. Sources, profile, per-check summaries, and the reproducible SI table are
in `results-data/production-validation/`. Supporting Table `production-validity`
follows `production-accounting`; SI now has seventeen tables and twelve figures.
LoQI's >=128-total-atom subset has 20.12% validity; this is an observed limitation,
not an unrun test. Structural validity does not establish ensemble diversity,
energy quality, experimental coverage, or combined molecule coverage across sources.

## Concise training and release documentation

Cite CoordToken for its architecture and tokenizer training methodology. Keep only
study-specific training, benchmark exclusions, representation-comparison exposure,
and sampling essentials in the SI. Do not restore corpus-audit narratives or
operational archiving TODOs to the paper. Available execution records and remaining
packaging gaps belong in `method-data/generation-records/README.md`. Retain material
limitations, especially different filtering protocols and unvalidated production
quality. Full production structural validation is complete; use the archived results
without rerunning it during manuscript editing. Results includes total structures, source output
counts, and mean saved ensemble size; the SI gives flexibility strata and failures.

## Verified ref source

The ref input is a frozen 4,838-entry subset of PDBbind v2020 refined, verified
byte-for-byte against official ligand files. It is not a CASF-2016 release.
Use “CASF core” and “PDBbind ref” in display labels, and core/ref for their shared
protocol. Preserve internal cohort keys and existing source paths. All 1,044 final
ref entries and all scores are unchanged. Exact membership, official archive URLs,
hashes, and reproduction are in `method-data/selection-audit/ref-source/`.
The official refined index has 5,316 entries; the subset omits 266 CASF-2016 core
entries and 212 others. Only the rationale for the latter omissions remains TODO.
This verified attribution supersedes earlier source uncertainty and “CASF ref” labels.

## Supporting Information organization

The current SI has eight numbered sections, a concise contents list, seventeen tables,
and twelve figures. Structural analyses precede the separate Qwen comparison;
pharmacophore allocation, sampling budgets, and production each have their own section.
Do not restore the dataset overview figure, redundant compact pharmacophore endpoint
table, or runtime bar chart to the included manuscript. Their archived assets remain.
The complete endpoint table and runtime procedures retain the underlying evidence.
Source-specific corpus allocation and storage-format details are in companion Markdown
files under `method-data/training-audit/` and `results-data/generation-production/`.
Preserve all reproducibility TODOs and use label-based references. This organization
supersedes older figure/table counts and placement instructions below.

## Supporting-figure layout

The supporting figures have been reviewed in both the combined manuscript
and standalone Supporting Information. Keep compact native figure dimensions,
caption-only protocol notes, and readable panel labels. The two molecule-by-method
heatmaps retain landscape pages; scatter maps retain equal coordinate scales.
The pharmacophore separation grid is redrawn from `coverage-primary.csv` by the
mixture renderer and shows the 1,000-conformer endpoint for both query coverage
and valid matching conformers per cached conformer. Its original PDF remains an
archived numerical reference. The 3D query examples retain their coordinate views.
Avoid reintroducing forced page breaks between short supporting analyses.
`appendix-data/verify.py` checks the current seventeen tables and twelve figures.

## Main-figure layout

The seven main figures use compact native canvas dimensions in their existing
renderers. Redundant overall titles and protocol footers are in the captions;
retain panel labels, units, method colors, numerical annotations, and legends
needed to interpret the data. The landscape maps retain equal coordinate scaling.
Main figures use flexible text-page placement, with aspect ratios preserved.
The layout was checked in a local Tectonic 0.17.0 / Biber 2.17 compile: pages
before the appendix decreased from 17 to 15, with no data or table changes.
Do not restore oversized canvases when rebuilding from archived measurements.

## Main-text space reduction

Main Tables 5 and 6 (pharmacophore allocation and flexibility-dependent budgets)
are now Supporting tables, included by the corresponding analysis appendices.
Keep their numerical summaries in Results and the allocation figure in the main text.
The acetazolamide torsional case study and figure are in
`torsional-diversity-appendix.tex`, with a brief Discussion reference. The figure
is defined there directly so it also renders in standalone Supporting Information.
Do not restore the sampling figure's forced page breaks. The shortened Conclusions
state the synthesis and resource contribution without repeating the Results tiers.
The review manuscript continues to include the full appendix.

# Manuscript authoring

## Main Methods and Supporting Methods

Keep `methods.tex` as a short overview of the evaluation design, generator/training
scope, metric meanings, filtering differences, pharmacophore matching, adaptive
budgets, and production. Exact settings and procedures belong in the selection,
training, evaluation-protocol, and production appendices. The evaluation appendix
now defines structural metrics and aggregation independently of the main text.
Preserve the distinctions between cached candidates, attempted slots, PB-passing
conformers, and production outputs. All current Results analyses must have a
brief main-text method and a detailed supporting account; do not duplicate full
procedures in both. Retain unresolved provenance/qualification TODOs.

## Dataset construction and runtime

The main narrative selects nominal 90:10 from the large-budget pharmacophore
coverage plateau because it preserves more geometric diversity. Runtime is
supporting operational evidence; it is not a controlled cross-model comparison.
This supersedes the older instruction to exclude all timing discussion.
Keep the evaluated CASF tiers (10/90/700/1,000) in the main text. Exact executed
production budgets and attempt accounting belong in `production-appendix.tex`;
do not attribute the evaluated schedule's savings to the production campaign.
The appendix also contains the plain-bar reference/optimized timing figure and
current numerical-quality qualifications. Do not relabel saved production outputs
as PB-valid or claim the optimized implementations were used for existing benchmark
tables. Evidence, renderer and source hashes: `results-data/generation-production/`.
Both manuscript entry points include the new content through `supporting-content.tex`.

## CASF flexibility-adaptive production budget, 4 December 2026

The Results now continue after the PLINDER-22 source-allocation experiment with a
CASF ref marginal-geometric-novelty analysis. The allocation experiment determines
source composition; the CASF analysis determines total attempted slots by strict
rotatable-bond count. The saturation analysis uses the paper's primary Qwen 1.7B FSQ
step-41054 pools, LoQI, and their 90:10 mixture on all 1,044 ref ligands.

The central rule uses a 0.75 Å state threshold and selects the smallest tested budget
for which at least 75% of ligands add no more than five states in the next 100 attempted
slots, sustained at every larger tested budget. The production tiers are 10 slots for
0--2 bonds, 90 for 3, 700 for 4, and a 1,000 cap for 5+. This requires 496,230 slots,
a 52.47% reduction from a uniform 1,000-per-ligand policy. At 900 slots, the median
90:10/Qwen state-count ratio is 100.00%; the LoQI/Qwen median is 41.26%.

Main Table 6 gives the merged production policy. Supporting tables report every exact
bond count for Qwen, LoQI, and 90:10 and vary the population target from 50% to 95%.
The shared Supporting Information now contains fourteen tables and twelve figures.
Preserve the interpretation boundaries: a state is a greedy RMSD representative, not
an energy basin; rejected-slot positions and stream order are deterministic imputations;
the 1,000 value for 5+ is a cap, not demonstrated saturation; attempted-slot savings
are not a generation-time estimate. Compact evidence and exact provenance are in
`results-data/casf-saturation-policy/`.

## Final generator-allocation experiment, 20 November 2026

Main Figure 7 and Table 5 report the ligand-led CDPKit PLINDER-22 allocation
experiment. The main manuscript cell is the prespecified stringent six-of-six,
0.5 Å condition, with cached-conformer budgets 20--1,000. Preserve the full-grid disclosure:
57,459 queries, 809 parents, and 2,688 primary family/requirement/radius/recipe/
budget cells. The compact evidence, source hashes, renderer, and exact values are
in `results-data/cdpkit-pharmacophore-mixture/`.

Shared-ligand queries are primary because they measure reusable arrangements that recur
across the observed poses of one ligand. Individual-ligand queries are corroborating;
interaction and shared-protein queries are secondary binding-site evaluations. LoQI leads
Qwen at budget 20, whereas Qwen gains with scale. At budget 1,000, the 90:10,
75:25, and 50:50 mixtures reach 93.4--93.7% shared-ligand coverage, compared with
92.7% for Qwen and 68.8% for the stronger RDKit control. The three mixtures differ
by only 0.30 percentage points, and paired intervals do not distinguish them.

At budget 1,000, mean cluster counts are Qwen 279.6, 90:10 273.6, 75:25
256.7, 50:50 220.5, and LoQI 100.7. The paper therefore does not declare one
mixture ratio optimal. A fixed mixture is reasonable; 50:50 is the simplest balanced
allocation, whereas Qwen-heavy allocations retain more geometric breadth. Main Figure 7
shows Qwen, LoQI, 90:10, 75:25, 50:50, and minimized RDKit in both panels.
The complete recipe-by-family endpoint, including 25:75 and raw RDKit, remains in the
SI. No combined
coverage--diversity or coverage--runtime score is defined, and timing is excluded
without a common execution protocol.

Supporting tables give query scope, the full high-budget endpoint, validity attrition,
and paired shared-ligand contrasts. Supporting figures show the four query constructions,
all-family coverage curves, and the complete requirement/radius grid. The older Pharmit
protein-contact/ATC48 experiment is not included in either manuscript entry point.
`conclusions.tex` is included after Discussion. Do not locally compile a preview unless
the author explicitly requests it.

## Energy Figure 2

Figure 2 has PLINDER (A,B), core (C,D), ref (E,F). PLINDER energies are saved
common-hydrogen MMFF94s single points on PB-passing subsets; clustering uses
full supplied pools over the same measurable molecules (21 for FlowR, 22 for
others). No new optimization or PB replay. PLINDER energy axis is logarithmic;
CASF axes and values stay linear/unchanged. Supporting Table S8 includes
PLINDER energy SDs; mean energies and paired differences apply to CASF only.
Reproduce with `results-data/plinder-energy/render.py` and the existing
`results-data/core-ref-protocol/build_energy_table.py`.

## Table ordering

Table 1 orders generators by increasing PLINDER C0.5; Table 2 orders them
by decreasing PLINDER MAT-R. Thus the best generator under each sorting metric
is last before the separate dashed ChEMBL3D-PB baseline. Keep generated-only
bold/underline rankings within each column. The source CSV ordering is not
a display rule; `results-data/three-dataset-tables/build_tables.py` applies it.

## Current figure layout

Main Figure 1 combines PLINDER diversity/MAT-R (A) with CASF core/ref
cluster count versus Best RMSD (B,C). Render it and Supporting Figure S8
(PLINDER threshold coverage/precision curves) with
`results-data/diversity-combined/render.py`. Old standalone PLINDER/CASF
artwork remains archived but is not included in either manuscript entry point.

Main figures now run from 1 to 6: combined diversity, energy, two-target
recovery/diversity, sampling curves, size/flexibility, and conformer landscapes.
Figure 5 marks sparse groups with asterisks only, without orange outlines.
The aggregate Qwen size/representation figure and its Results paragraph are in
the appendix as S2, followed by the molecule-level comparison as S3. Subsequent
SI figures run S4–S9, ending with PLINDER threshold curves. Keep label-based
references. Both PDF entry points share `supporting-content.tex` and include
eight supporting tables and nine supporting figures.

## Sampling Figure 4

Figure 4 contains PLINDER COV-R at 0.75 Å (A) and expected MAT-R (B) above
CASF core (C) and ref (D) recovery at 0.75 Å. PLINDER uses supplied pools
without a common PB filter; CASF counts rejected candidates against budget.
Do not restore the 80% recovery threshold panels. Horizontal dashed lines show
ChEMBL3D-PB recovery; vertical dashed lines show mean unfiltered ChEMBL counts
(81.2 core, 68.9 ref). These are descriptive budget references, not the
entry-specific ChEMBL-count experiment. Rebuild with
`results-data/plinder-sampling/render.py`; the combined
`results-data/core-ref-protocol/build_figures.py` calls it too.

## Appendix organization

Supporting content is grouped as evaluation panels, conformer generators and
training, evaluation procedures, and supporting analyses. Table order:
S1 core/ref selection; S2–S4 PLINDER selection/statistics/identities;
S5 generators; S6 Qwen training; S7 retained ensemble sizes; S8 energy.
The figure numbering above supersedes the dated notes below.

## Current Qwen comparison scope

Table 4 contains ten methods; Supporting Figure S8 contains eight (excluding minimized
baselines). Do not reintroduce the step-64000 CASF-dedup Qwen row. Supporting
Figures S6/S7 follow the same Table 4 selection. Supporting Figures S2/S3
use only the four v2 models: binned 0.6B/1.7B step66057 and FSQ 0.6B/1.7B
step41054. Their deduplicated, benchmark-filtered export lineage is documented
in method-data/training-audit/. Preserve the export-count and residual-overlap
qualifications. Figure 6 retains its existing pooled projection; its full landmark
source definition is necessary provenance, not an additional scored comparison.


## Current torsion procedure and PLINDER measurements, 16 November 2026

PLINDER torsion uses one ETKDGv3 starting conformer per molecule. Raw and
minimized pools are sampled separately from that geometry, each retaining
1,000 conformers. The minimized pipeline uses fresh torsion candidates,
MMFF94s and DG clash factor 0.7 before and after, with stereo rejection and
replacement sampling. Only PLINDER RDKit remains paired. Do not restore the
five-start recipe, raw-pool minimization, or constrained-retry account for torsion.

The published PLINDER raw/minimized rows update Tables 1/2/4, Figures 1/7,
and Supporting Figures S5/S6. Table S5 and Methods describe the current
procedure. All CASF results, energy and sampling data, and other methods
are unchanged, verified against the release databases. Exact source records,
reproduction and scope checks: `plinder22-data/independent-torsion/`.
Main Figure 6 landscapes and Figure 8 Qwen comparisons remain unchanged.

## Diversity visualization addition, 6 November 2026

The visualization contribution is main Figure 6, beside its PLINDER Results text.
The unchanged molecule-tracking and Qwen size/representation plots are now Figures
7 and 8. Existing Supporting Figures S1–S6 and all tables retain their numbering.
Main Methods gives a short visualization account; the evaluation appendix records
landmark selection, displayed sources, the companion link, reference-count annotations,
and projection limits. Examples are explicitly illustrative, not representative.

Only the presented landscapes and their explanation are added. Reference-weighting,
shared-gap reweighting, and sampling-budget experiments remain outside this addition.
Figure inputs, source hashes, reproduction, and checks are in
`results-data/conformer-landscapes/`. Leave changes uncommitted as requested.


## Dataset release is part of the intended paper

The author plans to construct and publicly release the conformer dataset with this
paper. Preserve that intended contribution in the Introduction and Discussion; do
not recast it as a separate future study. Dataset construction and release results
must be added when available, without describing unfinished work as completed.
The current benchmark results remain unchanged.


## Present only the evaluated study in manuscript prose

The author requests no history of prior runs, replaced datasets, or revision states
in the main text or appendix. Describe the evaluated panels and generation/training
procedures directly. Keep actual filtering steps/counts, checkpoint identifiers needed
to distinguish results, and unresolved reproducibility TODOs. Do not describe a model
still present in the results as an "older" run or discuss unused validation exports,
alternative ATC selection, superseded energies, or other checkpoints' results.
Internal evidence archives remain available for verification; their chronology does
not belong in rendered manuscript prose. No result rows or figures were removed.


## Main Methods shortened; procedures retained in appendix, 6 November 2026

At the author's request, main Methods is reduced from approximately 3,600 to 1,600
words. It retains evaluation design, panel identities, key training-exclusion
policies, validity/denominator differences, metric definitions, raw energy geometry,
and interpretation limits. The abstract briefly mentions the four Qwen variants'
identity and similarity exclusions. No results or data changed.

Exact selection counts stay in the selection appendices. Corpus/split preparation,
benchmark exclusions, tokenizer architecture/training, and language-model training
now appear in that order in `training-appendix.tex`. Repeated size/representation
training details are replaced with a short comparison-scope account. Classical
sampling, candidate accounting, energy settings, budget calculations, strata, and
display definitions are consolidated in `evaluation-protocol-appendix.tex`.
Outstanding provenance/runtime TODOs remain explicit there and in the selection and
training appendices. Both PDF entry points still include eight SI tables and six SI
figures; no appendix or result display has been dropped. Do not locally compile for
this source-only edit unless requested by the author.


## PLINDER selection source verification, 6 November 2026

`method-data/selection-audit/plinder/` now archives the frozen original 23-identity
shortlist, its September query list and the separate audit/corpus-writer scripts.
All 23 frequency triples agree with the grouped source parquet; all 22 evaluated
identities and SMILES match the shortlist after bortezomib removal. Methods keeps a
short selection account; the appendix specifies the source table, count definitions,
manual curation and the fact that the later ATC screen did not define this panel.
The October normalized-key v2 exclusion account remains authoritative. September
scripts are historical evidence, not proof of a checkpoint's training lineage.
Coordinate-extraction/cleaning, ref source and training follow-up TODOs remain.
No results, tables or figures changed.


## Full corpus deduplication and panel-specific exclusions, 6 November 2026

The author-supplied full description is archived in
`method-data/training-audit/deduplication-author-description.md`. Methods now separates
full-InChIKey corpus splitting and exact-string deduplication from the later benchmark
exclusions. Core285/PLINDER23 remove normalized matches plus specified fingerprint
neighborhoods; ref1236 adds normalized matches only. All panels share the jointly
filtered training source; ref analogues may also be removed by the other screens.
Do not describe ref exact matches as literal SMILES equality or call these scaffold splits.

The training appendix covers split precedence, whole-molecule holdouts, the nablaDFT
conformation-test exception, exact-duplicate counts, the bounded similarity expansion,
training-only final filtering and separate validation treatment. The tokenizer's original
development subset still needs a residual-overlap audit. Results notes strong Qwen
core recovery under neighborhood exclusion; Discussion does not attribute core/ref
performance differences to filtering. The panels are not a controlled exclusion ablation.
The ref source, older Qwen provenance and binned-export discrepancy TODOs remain.
No benchmark scores, tables or figures changed; there are still eight SI tables and
six SI figures, included in both PDF entry points.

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

## Appendix placement in the review manuscript

The curated appendix is included at the end of the main PDF again. Both
`acs-template.tex` and `supporting-information.tex` use `supporting-content.tex`,
so the eight supporting tables (S1–S8) and six supporting figures (S1–S6) stay
identical in either document. Keep this appendix visible in the main review
PDF; only the obsolete 18-candidate gallery is excluded. The separate SI entry
point remains available for eventual submission.


## Verified filtering account, 6 November 2026

Methods and Appendix Table S7 now give exact core/ref exclusion counts from
archived matching logs in `method-data/selection-audit/`. Existing S1–S6 numbers
are unchanged. The original ref archive source and upstream PLINDER cleaning
remain visible TODOs; do not infer either from local directory names.

## Curated Supporting Information, 5 November 2026

The 18-figure review gallery is removed from the compiled main manuscript.
The current separate SI has Tables S1–S6 and Figures S1–S6. S1/S2 figures remain
the dataset diagram and approved Qwen scatter. New S3/S4 refresh former C02/C07
for core94/ref1044; S5/S6 refresh C11/C14 for all Table 4 methods, independent
torsion pools, and the four-v2 validity comparison. Other candidates remain
historical assets only. Do not restore the review gallery during later updates.

Table S1 now records retained counts for both CASF panels/targets; S2–S4 are the
PLINDER screen, statistics, and identities; S5 is generator provenance and S6
is energy. Former S1/S3/S4 are excluded as unused or repeated summaries. Main
Methods/Results and captions use the new SI numbering. Current reproduction and
selection decisions are in `appendix-data/README.md`; use `appendix-data/build.py`
and `appendix-data/verify.py`, not the historical candidate renderer.


## Independent PLINDER torsion baselines

The current raw/minimized PLINDER torsion rows use
`torsion_independent_raw_druglike` and `torsion_independent_minimized_druglike`.
Both start from five ETKDGv3 conformers built from isomeric SMILES, without
experimental coordinates. The reference-seed dagger and qualification are removed.
Tables 1/2/4/S4 and Figures 1/6 use the new results. LoQI now leads PLINDER precision;
raw torsion slightly exceeds FlowR in 0.5 Å clusters. CASF results are unchanged.
Exact sources, seed audit, and reproduction are in `plinder22-data/independent-torsion/`.
This supersedes earlier instructions to mark these two rows as reference-seeded.

## Approved Qwen size and representation comparison

Figure 7 compares the four v2 configurations (0.6B/1.7B, binned/FSQ), with size
effects above representation effects. Supporting Figure S2 contains the approved
simplified molecule-level scatter, CASF zooms, and only Actinonin labeled.
Both use ref1044 and PLINDER22. The v2 binned 0.6B step66057 checkpoint in these
figures is distinct from the older CASF-dedup step64000 row in Table 4/Figure 6.
Do not replace existing table rows with these additional runs. Training exposure
differs between representations; do not describe this as an isolated causal
encoding effect. Sources and reproduction: `results-data/qwen-size-representation/`.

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


## Figure 5 scope, 26 October 2026

Figure 5 now shows CASF core and ref only, in two rows with size and flexibility
columns. The author removed PLINDER from this display; do not restore it when
refreshing figures. PLINDER measurements remain archived, and its other figures
and tables retain their approved scope. This supersedes earlier three-dataset
Figure 5 instructions below.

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


## Figure 1 panel layout, 26 October 2026

Figure 1 places A across the top and B/C at bottom left/right. A retains all ten
methods. B/C show only RDKit raw, MCF, FlowR, Torsional Diffusion, NExT-Mol, LoQI,
and Qwen, in that legend order. The existing palette is preserved; RDKit raw
has a dashed curve. This supersedes the earlier all-ten-method curve scope.
Tables and Figure 5 retain the minimized and reference-seeded torsion results.

## Finalized PLINDER minimized baselines, 26 October 2026

PLINDER now contains ten methods, adding `rdkit_random_minimized_22_druglike`
and `torsion_minimized_22_druglike`. Tables 1/2/4/S4 and Figures 1/5 include both.
Use the existing wide layouts and palette; raw classical curves are dashed,
minimized curves dotted. Mark both PLINDER torsion variants as reference-seeded.
These runs minimize the existing raw conformers, unlike the separately sampled
CASF pools. The paper archive records 22 x 1,000 conformers per run, MMFF94s,
rebuilt hydrogens, 500 iterations, and retention of unconverged outputs.
Raw baseline validity/energy records use corrected atom-order checks restricted
to the cleaned 22 identities; their COV/MAT/clustering remain unchanged.
Minimized torsion now leads PLINDER COV-P and MAT-P at the primary cutoff;
LoQI leads precision among learned methods. The six-learned-method review
candidates keep their stated subset. See `plinder22-data/minimized-runs/README.md`.
This supersedes earlier eight-method and raw-only PLINDER statements below.

## Completed core/ref energy and sampling, 26 October 2026

Figures 3, 4, and B1 now contain CASF core/ref rows using the approved style.
Their stable artwork names are `figure-energy-dispersion`,
`figure-3-sampling-budget`, and `figure-budget-combined`. Rebuild them with
`results-data/core-ref-protocol/build_figures.py`. Supporting Table S9 has two
stacked dataset sections, rebuilt by `build_energy_table.py` in that directory.
The ref energies are completed common-hydrogen MMFF94s calculations, not archived
energies or placeholders. Sampling curves use the same exact pre-PB protocol as
core. Preserve finite outliers and record the one undefined ref FlowR energy.
Results describes trends and the different core/ref ordering at 80% recovery.
Main tables, PLINDER, and original Qwen identity remain as previously approved.
This supersedes all earlier core-only energy/sampling instructions below.

## Approved layout refinement, 22 October 2026

The author selected option A for all four main tables: full-width typeset tables,
short headers, light alternating shading, and no resizebox shrinkage. Tables 1/2
retain PLINDER/core/ref groups. Table 3 retains paired targets per method and
CASF core/ref only. Table 4 groups reference agreement separately from pool
checks; supplied count is descriptive and no longer ranked. All values and
method orders are unchanged.

Figure 5 now contains PLINDER/core/ref rows and size/flexibility columns.
PLINDER reports mean COV-R@0.75 from full supplied pools; CASF reports Hit@0.75
from PB-filtered fixed-target pools, with the stored baseline unchanged. Sparse
and empty groups remain explicit. Its renderer and source lineage are in
`results-data/size-flexibility/`; the stable artwork filename is
`figures/figure-4-size-flexibility.*`. Energy and sampling figures remain core-only.
This section supersedes conflicting earlier layout and size-figure instructions.

## Cleaned PLINDER-22 update, 21 October 2026

This section supersedes earlier PLINDER counts and display instructions below.
All active PLINDER displays now use 22 molecules and 1,067 cleaned references
from the 20 October release. Bortezomib and three wrong-stereo reference records
are excluded. Clustering and occupancy use full supplied pools, not 200-conformer
subsets. Coverage uses RMSD <= threshold for every method; all nearest distances
are finite. PB is measured separately and is not applied to coverage/clustering.
The Qwen identity remains 1.7B FSQ step47023; no retrained outputs are substituted.

`plinder22-data/` archives per-molecule results, nearest distances, reference
records, input hashes, and reproduction scripts. Tables 1/2 retain PLINDER first,
then CASF core/ref; PLINDER largest-cluster fractions are now populated. Table 3
remains CASF-only. Tables 2/4/S4 and all curves share one consistent distance source.
S6/S7 and Supporting Figure S1 describe the cleaned collection. S5 retains the
original identity-screen criteria. Historical files named plinder23 are retained
where needed for stable includes/labels; the current companion identity CSV is
`method-data/plinder22-molecules.csv`.

Figure 1 now combines PLINDER diversity versus MAT-R, COV-R, and COV-P for eight
methods. Figure 2 compares CASF core/ref diversity versus Best RMSD. The remaining
energy, budget, and size figures are core-only, using unchanged measurements.
The old standalone PLINDER threshold figure is no longer included. PLINDER review
candidates C11-C18 are refreshed; C18 retains three examples after bortezomib removal.
CASF artwork and Table 3 are unchanged. Preserve the existing colors and wide tables.

Rebuild tables with `results-data/three-dataset-tables/build_tables.py` and
`results-data/build_druglike_table.py`; current plots/inventory with the scripts in
`plinder22-data/` and `results-data/three-dataset-tables/plot_casf.py`.
Do not compile a local manuscript preview. Validate values and source references;
the user reviews the compiled paper in Overleaf.

Outstanding upstream metadata: original cleaning/extraction code, full reference
release lineage, protonation/tautomer and alternate-location handling. Existing
Qwen training-exclusion and retraining follow-ups remain. The refreshed caches
resolve the old table/curve inconsistency, not those separate metadata questions.

This is the canonical manuscript directory in `YerevaNN/casf-benchmark-paper`.
Follow the repository-root AGENTS.md for the authorized commit/push workflow.

Before drafting or revising this paper, read:

- [WRITING_GUIDELINES.md](WRITING_GUIDELINES.md) for language, logical coherence,
  and handling of evidence.
- [MANUSCRIPT_OUTLINE.md](MANUSCRIPT_OUTLINE.md) for the scientific question,
  section structure, literature placement, and unfinished analyses.

Use these as authoring guidance, not as evidence that a result has been measured
or that a journal requirement has been verified. Follow the user's current
instructions when they change the scope or structure.

The user has explicitly designated the biologist's report as the governing
scientific perspective for the whole paper, including Introduction and Results.
Before changing the framing or transitions, consult
`/mnt/weka/mbedrosian/code/casf-benchmark/docs/jcim_publication_report_2026_09_14.html`
(especially sections 2, 5, 7, 12, and 14). The central contribution is evaluation
and selection of generators for recovery of bioactive conformations, using
observed bound ligand geometries as structural references. Sampling budget
qualifies recovery; diversity is an incomplete indicator; size and flexibility
identify difficult ligands; multiple references distinguish coverage from
concentration near observations. Qwen performance is a result within that
evaluation, not the organizing purpose. The corrected archived data supply
the numerical evidence: do not restore the HTML's older values, treat its
proposed experiments as completed, or reintroduce analyses the user excluded.
Preserve this framing when drafting Discussion, Conclusions, abstract, and title.


## Historical scope before the cleaned release

The author's scope decision (19 October 2026) leads with PLINDER's multiple
experimental references, with CASF core94 and ref as complementary evaluations.
Tables 1–2 have three wide column groups in that order. Table 1 repeats cluster
counts at 0.5/1.0 Å and largest-cluster fraction at 1.0 Å; unavailable PLINDER
occupancy remains pending. Table 2 uses PLINDER COV-R@0.5, COV-R@0.75 and MAT-R,
and CASF Hit@0.5, Hit@0.75 and Best RMSD. Retain the existing method order.
Table 3 excludes PLINDER: core/ref are column groups, with paired 1,000 and
ChEMBL-count rows per method and the stored baseline separate and last.
Its order remains decreasing core Best RMSD at 1,000 candidates.
Rebuild Tables 1–3 with results-data/three-dataset-tables/build_tables.py.
Results should describe trends without repeating rows of numerical results.

All displayed results still use the original Qwen checkpoint and PLINDER-23.
Do not relabel them as retrained or PLINDER-22 results. The author reports core
exclusions at fingerprint similarity 0.4 and ref exact-match exclusions; the
fingerprint definition, threshold boundary and PLINDER training-overlap policy
still require records. PLINDER currently uses supplied pools and up-to-200
subsets for clustering; CASF uses PB-filtered ensembles. Preserve these distinctions.

Figures are unchanged by the table revision: Figures 1–4 and B1 describe core,
and Figure 5 describes PLINDER. Figure 1 compares 0.5 Å clusters with Best RMSD;
Figure 2 uses the common-hydrogen MMFF94s energy protocol in energy-data/.
Figure 3 retains the Table 3 method order. Clustering radii remain distinct
from recovery cutoffs. See MANUSCRIPT_OUTLINE.md for current placement.

Read METHODS_NOTES.md before revising Methods: it records evidence and unresolved
metadata. methods.tex contains the benchmark Methods draft and is included by
acs-template.tex. Read RESULTS_NOTES.md before revising results.tex: the HTML
report supplies the interpretation, while corrected exports supply the numbers.
The dataset diagram and generator table are Supporting Figure S1 and Table S8.
Main Methods describes scientific procedures without code-level syntax.
introduction.tex is the Introduction draft. Tables are in tables/ and numbered
figure definitions are in figures.tex, with artwork in figures/.
The current figure artwork and source records are identified in README.md and
results-data/. The older build_figures.py and figure-data/ remain historical. Methods must describe only the analyses used in Results, tables, or figures.
Energy-window experiments remain outside scope. The author has combined the sampling analyses
after Figure 3 as Figure B1, showing Qwen, LoQI, FlowR, and NExT-Mol only.
Panel A uses Hit@0.75 on a 50–95% axis without shading; both budget axes are
linear with direct endpoint labels. Panel B gives the RMSD threshold for 80% expected
recovery. Keep Results observational and explain sampling in Methods without a formula.
They use exact uniform-subset recovery with rejected candidates retained in the
budget; see sampling-data/ and sampling-figure-options.tex. Historical valid-only
random-K analyses are not their data source. Front and end matter still contain
upstream examples; Discussion is a working draft and Conclusions remain
to be written. Replace
sample names and claims only with verified information or explicit placeholders.
For manuscript-only edits, check citations and cross-references in the source.
Do not compile local previews: the user reviews changes in Overleaf.
Python pipeline tests are not needed.

For Tables 1–3, best/second-best highlighting ranks generated methods only.
ChEMBL3D is an unranked baseline, always shown without bold or underlining.

The dataset-release checklist (former Table 5) remains removed. Figure 5 now
shows COV-R and COV-P versus RMSD threshold for the six PLINDER generators,
with 0.75 Å marked. Preserve Table 4 and the earlier figure assets as history.
The curves use cached distances and are archived in plinder-threshold-data/.
Small cache/table differences remain an explicit author follow-up before final evaluation.

Table 4 now includes RDKit raw and crystal-seeded torsion raw alongside the six
learned methods. Highlight the best two distinct unrounded values, sharing ties:
higher COV-R/P and PB pass, lower MAT-R/P. Mean supplied count is ranked by
size only. Keep the reference-seeded torsion label and Methods qualification.
Figure 5 remains the six-learned-method threshold comparison.
