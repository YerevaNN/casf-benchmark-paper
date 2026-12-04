# Conformer-budget and geometric-saturation study: complete experimental and manuscript record

**Status:** internal research documentation<br>
**Document date:** 4 December 2026<br>
**Paper repository:** [YerevaNN/casf-benchmark-paper](https://github.com/YerevaNN/casf-benchmark-paper)<br>
**Analysis repository:** [YerevaNN/casf-benchmark](https://github.com/YerevaNN/casf-benchmark)<br>
**Final paper integration:** [`090f2a5`](https://github.com/YerevaNN/casf-benchmark-paper/commit/090f2a595f0589d5d17fca49c6a1ad50a606afba)<br>
**Analysis and exploratory archive:** [`97806c9`](https://github.com/YerevaNN/casf-benchmark/commit/97806c9e68800f88876e87085daad81c591f166a), [benchmark PR #4](https://github.com/YerevaNN/casf-benchmark/pull/4)

This document records the complete conformer-budget discussion and analysis developed
after Qwen and LoQI had been selected as the two production generators. It begins with
the checkpoint-matched marginal-geometric-novelty result that was placed in the paper.
It then records the earlier recovery-retention analyses, the formal noninferiority
policy, the switch from recovery to geometric diversity, the 75:25 and 90:10 saturation
studies, the parameter sensitivities, and the checkpoint correction that changed the
final numerical tiers.

The purpose is decision traceability. A reader should be able to tell:

1. what the final paper claims;
2. exactly how each reported number was obtained;
3. which Qwen checkpoint and LoQI pool were used;
4. which analyses were exploratory or superseded;
5. why the final experiment measures marginal geometric novelty rather than only
   recovery of one crystal structure; and
6. where the code, figures, tables, per-ligand records, configuration, and hashes live.

The machine-readable archives, rather than this prose, remain the numerical source of
truth.

## 1. Status at a glance

| Analysis | Main question | Source configuration | Outcome | Paper status |
| --- | --- | --- | --- | --- |
| Raw recovery-retention v1 | How many random candidates retain 90% of recovery at 1,000? | Qwen step 47,023 and LoQI, separately | Exact bond counts plus illustrative 0–3/4–6/7–9/10+ ranges | Not used |
| Rounded recovery rule v1 | Can the raw K90 values become a simple operational rule? | Same separate sources | 50/500/800/800 by illustrative range | Not used |
| Raw recovery-retention v2 | What are K90, K95, and K99 at 0.50, 0.75, and 1.00 Å without preselecting ranges? | Same separate sources | Full exact-count tables; no selected rule | Not used |
| Recovery noninferiority heuristic | Which ≤3-tier ligand-only rule loses no more than 1 recovery point versus 1,000? | Step-47,023 Qwen/LoQI mixtures | RB ≤3: 100; RB >3: 1,000 | Not used |
| Hit-count perspective | Should the endpoint be the number of reference-close conformers instead of at least one? | Conceptual extension | Rejected as a diversity proxy because many close hits can be duplicates | Not run as the paper endpoint |
| Geometric novelty v2 | When does another block mostly repeat already generated geometry? | 75:25, step-47,023 Qwen + LoQI | Central 0.75 Å tiers 10/150/800/1,000 before direct-coverage correction | Superseded |
| Rule-parameter sensitivity | Are 5 states, 100 slots, and 75% arbitrary? | Same 75:25 stream | Tested 50/100/200-slot windows, 2.5/5/10 states per 100, and 50–95% population targets | Supporting decision evidence; not in final paper tables |
| Source-separated 90:10 novelty | Does early LoQI stopping mean better coverage, and what happens under the chosen mix? | Step-47,023 Qwen, LoQI, and 90:10 separately | 10/125/900/1,000; 49.03% workload reduction | Superseded by checkpoint-matched rerun |
| Checkpoint-matched 90:10 novelty | What budget is supported for the exact Qwen model used in the paper? | **Step-41,054 Qwen**, same LoQI, and 90:10 separately | **10/90/700/1,000; 52.47% workload reduction** | **Final paper result** |

The generator-allocation experiment that precedes this study is documented separately
in [the pharmacophore allocation study history](pharmacophore-allocation-study-history.md).
That analysis establishes a high-budget allocation plateau and motivates carrying
forward 90:10 as a Qwen-heavy, breadth-preserving operating point. It does not prove
that 90:10 is uniquely optimal and it does not determine the total conformer budget.

---

# Part I. Final result used in the paper

## 2. The scientific question after selecting the generators

The PLINDER-22 allocation experiment answered a source-composition question:

> Given a fixed total library size, how should its slots be divided between Qwen and
> LoQI?

The present CASF experiment answers a different question:

> Once the 90:10 source composition is fixed, how large should the total library be for
> ligands with different flexibility?

These questions must be kept separate. A ratio such as 90:10 says nothing by itself
about whether a ligand needs 10, 100, 700, or 1,000 total slots. Likewise, an adaptive
total budget should not be used retrospectively to choose the source ratio.

The paper carries forward 90:10 because the PLINDER-22 mixtures at 1,000 cached
conformers have nearly indistinguishable stringent shared-ligand coverage—93.40% for
90:10, 93.69% for 75:25, and 93.70% for 50:50—while the Qwen-heavy mixture retains more
of Qwen's geometric breadth. Mean 0.5 Å cluster counts at 1,000 are 279.63 for Qwen,
273.60 for 90:10, 256.74 for 75:25, 220.46 for 50:50, and 100.68 for LoQI. The paper
therefore calls 90:10 a breadth-preserving operating point on an allocation plateau,
not an optimum discovered by fitting.

Generation time was not used to select the ratio or the adaptive budgets. Qwen and
LoQI were not benchmarked under one common hardware, batching, and parallel-execution
protocol.

## 3. Final production rule

The final paper rule is:

```text
strict RDKit rotatable bonds 0–2  -> 10 attempted slots total  -> 9 Qwen + 1 LoQI
strict RDKit rotatable bonds 3    -> 90 attempted slots total  -> 81 Qwen + 9 LoQI
strict RDKit rotatable bonds 4    -> 700 attempted slots total -> 630 Qwen + 70 LoQI
strict RDKit rotatable bonds >=5  -> 1,000-slot production cap -> 900 Qwen + 100 LoQI
```

| Strict rotatable bonds | CASF ligands | Total slots | Qwen slots | LoQI slots | Interpretation |
| ---: | ---: | ---: | ---: | ---: | --- |
| 0–2 | 343 | 10 | 9 | 1 | Central stopping criterion met |
| 3 | 180 | 90 | 81 | 9 | Central stopping criterion met |
| 4 | 148 | 700 | 630 | 70 | Central stopping criterion met |
| ≥5 | 373 | 1,000 | 900 | 100 | Production cap; stopping criterion not met |

The exact manuscript table is
[`jcim-overleaf/tables/saturation-policy.tex`](../jcim-overleaf/tables/saturation-policy.tex).
The ≥5 row must not be described as saturation at 1,000. It means only that 1,000 was
the available production cap and that the experiment did not justify reducing it.

## 4. Cohort and descriptor

The derivation cohort is the frozen, structure-deduplicated CASF reference set:

| Cohort item | Count |
| --- | ---: |
| Original CASF reference entries | 1,236 |
| Unique stereochemical ligand identities retained | 1,044 |
| Multi-crystal compounds | 114 |
| Entries belonging to those compounds | 306 |
| Entries excluded by the frozen selection | 192 |

The selected crystal for each identity was chosen by a deterministic SHA-256 rule that
did not inspect any generator output, RMSD, recovery result, or geometric-state count.
The manifest is
[`data/mapping/casf16_ref_dedup_selection_v1.csv`](https://github.com/YerevaNN/casf-benchmark/blob/97806c9e68800f88876e87085daad81c591f166a/data/mapping/casf16_ref_dedup_selection_v1.csv),
selection version `casf-ref-dedup-v1`.

Strict rotatable-bond counts were recalculated from the canonical ligand structure with
RDKit `rdMolDescriptors.CalcNumRotatableBonds(strict=True)`. Generator-provided
rotatable-bond metadata was not used.

| Strict rotatable bonds | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 | 13 | 14 | 17 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Ligands | 55 | 111 | 177 | 180 | 148 | 131 | 101 | 54 | 41 | 16 | 11 | 8 | 5 | 4 | 1 | 1 |

Every exact bond count was analyzed before adjacent counts were merged. The ranges were
therefore outputs of the operational result, not bins fixed in advance. Counts 0, 1,
and 2 were merged because the 90:10 policy returned the same 10-slot decision. Counts
5 and above were merged because all were unresolved and received the same 1,000-slot
cap, not because they had identical novelty curves.

## 5. Exact generator checkpoints and pools

The final rerun uses the same Qwen checkpoint as the updated paper:

| Source | Final identity | Saved pool root |
| --- | --- | --- |
| Qwen | `qwen_1p7b_v2_coordtoken_step41054` / Qwen 1.7B FSQ, training step 41,054 | `/mnt/weka/mbedrosian/pharma_generation_analysis/v2_1p7b_coordtoken_step41054/casf_benchmark_runs/qwen_1p7b_v2_coordtoken_step41054_ref/generation/qwen_1p7b_v2_coordtoken_step41054_fixed` |
| LoQI | `loqi_raw_fixed` | `/mnt/weka/mbedrosian/codex_dir/loqi/generations/casf16_ref_loqi_1k/generation/loqi_raw_fixed` |

The earlier exploratory studies used
`qwen_1p7b_fsq_bigdata_step47023_fixed`. Step 41,054 and step 47,023 are not two
checkpoints on one directly comparable training trajectory; they identify different
model runs/exports and different generated pools. A smaller step number therefore does
not mean that the final model is simply an earlier version of the old one.

The LoQI pool did not change during the checkpoint correction. All changed final
numbers arise from replacing the Qwen pool and rebuilding the Qwen-only and 90:10
streams.

## 6. What an attempted slot means

The analysis is defined in attempted-slot space, not only among successful conformers.
PoseBusters-rejected, invalid, or missing outputs consume slots and cannot create a
geometric state.

The original position of rejected Qwen and LoQI outputs was not retained. For each
ligand and source, the analysis therefore constructs a reproducible 1,000-slot stream:

1. load every saved PoseBusters-passing conformer;
2. add enough empty records to reach 1,000 slots;
3. shuffle valid and empty slots with a stable seed derived from seed `20261125`, ligand
   identity, source, and stream purpose.

For the 90:10 policy, every ten-slot block contains nine Qwen slots and one LoQI slot.
The ten items are shuffled within the block using a second stable, ligand-specific
seed. This guarantees the source ratio without forcing the LoQI slot to appear in the
same position in every block.

The mixed stream has capacity 1,110 attempted slots from the two 1,000-slot source
pools. A 1,000-slot decision plus its 100-slot look-ahead consumes 990 Qwen and 110
LoQI source slots. Pure-source streams have only 1,000 slots and can therefore be
tested only through K=900 when a next-100 block is required.

This imputation is reproducible, but it is still an imputation. The paper explicitly
states that one deterministic ordering was used because the original failed-output
positions were unavailable.

## 7. What a “new geometric state” means

This endpoint does not compare a generated conformer with the crystal structure. It
compares each generated conformer with the states already accumulated for the same
ligand.

Conformers are processed sequentially:

1. The first valid conformer becomes the first state representative.
2. For each later valid conformer, calculate symmetry-aware aligned heavy-atom RMSD to
   every accepted representative.
3. If the conformer is less than 0.75 Å from any representative, count it as another
   sample of an existing state.
4. If it is at least 0.75 Å from every representative, count one new state and retain
   it as a representative for later comparisons.
5. Empty or rejected attempted slots add neither a valid conformer nor a state.

If a ligand has 73 states after K slots and the next 100 slots add five conformers that
are each at least 0.75 Å from every state accepted before them, then its marginal
novelty at K is five new states per next 100 slots.

This is a greedy, order-dependent state count. A “state” is an operational geometric
cluster representative at the declared RMSD resolution. It is not asserted to be a
thermodynamic basin, a bioactive state, or a distinct minimum on an energy landscape.

## 8. The stopping rule, written formally and plainly

For ligand `i`, let `S_i(K)` be the number of accepted 0.75 Å geometric states after K
attempted slots. Define the next-block novelty as:

```text
delta_i(K) = S_i(K + 100) - S_i(K)
```

For each exact strict rotatable-bond count `r`, define the passing fraction:

```text
F_r(K) = fraction of ligands with rotatable-bond count r for which delta_i(K) <= 5
```

The central stopping budget is the smallest tested K for which:

```text
F_r(K) >= 0.75
```

and `F_r(K') >= 0.75` at every larger tested K'. Requiring the condition to persist
prevents one unusually quiet next-100 block from being called saturation.

In plain language:

> Stop at the earliest tested budget where at least three of every four ligands of that
> exact flexibility add no more than five new 0.75 Å states in another 100 attempted
> slots, and where the same statement remains true at every later tested budget.

The tested K values were:

```text
10, 20, 30, 40, 50, 60, 70, 80, 90, 100,
125, 150, 175, 200, 250, 300, 350, 400, 450, 500,
600, 700, 800, 900, 1,000
```

No interpolation or fitted smooth curve was used to invent an untested stopping value.
The central settings—0.75 Å, five states, 100 slots, and 75% of ligands—are declared
operating choices, not physical constants estimated from nature.

## 9. Exact final stopping results before merging

| Strict rotatable bonds | Ligands | Qwen only | LoQI only | 90:10 Qwen/LoQI |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 55 | 10 | 10 | 10 |
| 1 | 111 | 10 | 10 | 10 |
| 2 | 177 | 20 | 10 | 10 |
| 3 | 180 | 90 | 10 | 90 |
| 4 | 148 | 700 | 50 | 700 |
| 5 | 131 | >900 | 150 | >1,000 |
| 6 | 101 | >900 | 450 | >1,000 |
| 7 | 54 | >900 | 800 | >1,000 |
| 8 | 41 | >900 | >900 | >1,000 |
| 9 | 16 | >900 | >900 | >1,000 |
| 10 | 11 | >900 | >900 | >1,000 |
| 11 | 8 | >900 | >900 | >1,000 |
| 12 | 5 | >900 | >900 | >1,000 |
| 13 | 4 | >900 | >900 | >1,000 |
| 14 | 1 | >900 | >900 | >1,000 |
| 17 | 1 | >900 | >900 | >1,000 |

An inequality means “not demonstrated by the stated maximum.” It does not mean that
the next integer budget would pass. Pure sources end at >900 because slots 901–1,000
are needed as look-ahead; the 90:10 stream can directly test K=1,000.

![Checkpoint-matched stopping budgets](figures/conformer-budget-study/final-source-policy-stopping-budgets.png)

The exact source-control table appears in Supporting Table S13:
[`jcim-overleaf/tables/supporting-saturation-policy.tex`](../jcim-overleaf/tables/supporting-saturation-policy.tex).
The machine-readable rows are in
[`coverage-rules.csv`](../jcim-overleaf/results-data/casf-saturation-policy/coverage-rules.csv).

## 10. Workload calculation

The final total follows directly from the cohort composition and the four assigned
budgets:

| Group | Arithmetic | Slots |
| --- | ---: | ---: |
| RB 0–2 | 343 × 10 | 3,430 |
| RB 3 | 180 × 90 | 16,200 |
| RB 4 | 148 × 700 | 103,600 |
| RB ≥5 | 373 × 1,000 | 373,000 |
| **Adaptive total** |  | **496,230** |
| Uniform 1,000 total | 1,044 × 1,000 | 1,044,000 |
| **Slots avoided** | 1,044,000 − 496,230 | **547,770** |

The reduction is:

```text
547,770 / 1,044,000 = 0.5246839080459771 = 52.46839080459771%
```

The manuscript reports 52.47%. This is a reduction in attempted slots on the observed
CASF composition, not a hardware-matched wall-time or monetary-cost estimate.

The complete population-target workload table is
[`workload.csv`](../jcim-overleaf/results-data/casf-saturation-policy/workload.csv).

## 11. Why LoQI’s earlier stopping does not mean broader coverage

LoQI reaches the novelty cutoff earlier for many bond counts. A stopping budget alone
cannot tell whether that means efficient coverage or simply a smaller accumulated set.
We therefore compared the number of accepted geometric states after the same 900-slot
budget.

Across all 1,044 ligands:

| Comparison at 900 slots | Result |
| --- | ---: |
| Median 90:10 state count / Qwen state count | 1.0000 = 100.00% |
| Interquartile range of 90:10 / Qwen | 0.953887–1.000000 = 95.39–100.00% |
| Mean 90:10 / Qwen | 1.001787 |
| Median LoQI / Qwen | 0.412649 = 41.26% |
| Mean LoQI / Qwen | 0.504554 |
| Ligands where 90:10 has more states than Qwen | 228 |
| Ligands where 90:10 has the same states as Qwen | 304 |
| Ligands where 90:10 has fewer states than Qwen | 512 |

The median state counts at 900 illustrate the flexibility trend:

| Strict RB | Qwen median states | LoQI median states | 90:10 median states |
| ---: | ---: | ---: | ---: |
| 0 | 1.0 | 1.0 | 1.0 |
| 1 | 2.0 | 2.0 | 2.0 |
| 2 | 5.0 | 3.0 | 5.0 |
| 3 | 18.5 | 7.0 | 18.0 |
| 4 | 58.5 | 15.0 | 57.0 |
| 5 | 101.0 | 23.0 | 100.0 |
| 6 | 212.0 | 45.0 | 203.0 |
| 7 | 248.0 | 70.5 | 241.5 |
| 8 | 370.0 | 94.0 | 354.0 |
| 9 | 611.0 | 168.0 | 585.0 |

![Checkpoint-matched state yield at 900 slots](figures/conformer-budget-study/final-source-policy-state-yield-at-900.png)

The correct interpretation is therefore: LoQI’s smaller stopping budgets accompany a
smaller accumulated geometric set. The 90:10 mixture, in contrast, retains the Qwen
state count at the median while preserving a LoQI contribution. The experiment does not
prove that every LoQI state is complementary or that 90:10 dominates pure Qwen for every
ligand.

Per-count means, medians, upper quartiles, valid yields, next-block novelty, and passing
fractions are in
[`state-yield-at-900.csv`](../jcim-overleaf/results-data/casf-saturation-policy/state-yield-at-900.csv).
Per-ligand ratios are summarized in
[`retention-at-900.csv`](../jcim-overleaf/results-data/casf-saturation-policy/retention-at-900.csv).

## 12. Sensitivity to the 75% population target

The final checkpoint-matched 90:10 stream was recalculated at 50%, 75%, 80%, 90%, and
95% direct ligand coverage while keeping the 0.75 Å state definition, five-state
cutoff, and 100-slot look-ahead fixed.

| Strict RB | Ligands | 50% pass | 75% pass | 80% pass | 90% pass | 95% pass |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 55 | 10 | 10 | 10 | 10 | 10 |
| 1 | 111 | 10 | 10 | 10 | 10 | 10 |
| 2 | 177 | 10 | 10 | 20 | 50 | 175 |
| 3 | 180 | 20 | 90 | 125 | 350 | 600 |
| 4 | 148 | 250 | 700 | 900 | >1,000 | >1,000 |
| 5 | 131 | 600 | >1,000 | >1,000 | >1,000 | >1,000 |
| ≥6 | 242 | >1,000 | >1,000 | >1,000 | >1,000 | >1,000 |

![Checkpoint-matched passing fractions](figures/conformer-budget-study/final-source-policy-passing-curves.png)

The rigid end is stable, while RB 3 and RB 4 depend strongly on how much of the ligand
population must satisfy the rule. At 90%, RB 3 rises from 90 to 350 and RB 4 is
unresolved by 1,000. The final 75% target is therefore a transparent middle operating
choice, not a value discovered uniquely from the data.

The exact table is Supporting Table S14 in
[`jcim-overleaf/tables/supporting-saturation-policy.tex`](../jcim-overleaf/tables/supporting-saturation-policy.tex).

## 13. What the final experiment supports

It supports the following statements:

- assigning 1,000 attempted slots to every rigid CASF ligand is highly redundant at a
  0.75 Å geometric-state resolution;
- required budget rises sharply with strict rotatable-bond count;
- the central observed-pool rule supports 10, 90, and 700 slots for RB 0–2, RB 3, and
  RB 4, respectively;
- ligands with at least five rotatable bonds still show substantial marginal novelty,
  so no reduction below the 1,000-slot cap is justified by this experiment;
- the 90:10 stream preserves Qwen’s state count at the median at a common budget; and
- on this cohort composition, the adaptive schedule uses 52.47% fewer attempted slots
  than uniform 1,000.

It does not establish that:

- all physical, thermodynamic, or bioactive conformational space has been covered;
- 1,000 slots are sufficient for flexible ligands;
- 0.75 Å, five states, 100 slots, or 75% are universal constants;
- a greedy state count is independent of generation order;
- rotatable-bond count captures ring motion, macrocycles, conjugation, or every other
  source of conformational complexity;
- LoQI’s smaller stopping budgets demonstrate superior space coverage;
- 90:10 is the unique optimal generator allocation; or
- a 52.47% slot reduction is a 52.47% runtime reduction.

## 14. Where the final result appears in the paper

The final paper integration is commit
[`090f2a5`](https://github.com/YerevaNN/casf-benchmark-paper/commit/090f2a595f0589d5d17fca49c6a1ad50a606afba).

| Manuscript location | Role |
| --- | --- |
| [`methods.tex`](../jcim-overleaf/methods.tex) | Declares step 41,054, LoQI, 90:10 stream, attempted-slot imputation, new-state definition, stopping rule, and population sensitivities |
| [`results.tex`](../jcim-overleaf/results.tex) | Reports 10/90/700/1,000, 496,230 slots, 52.47%, and common-budget source controls |
| [`tables/saturation-policy.tex`](../jcim-overleaf/tables/saturation-policy.tex) | Main Table 6 with final production tiers and source splits |
| [`saturation-policy-appendix.tex`](../jcim-overleaf/saturation-policy-appendix.tex) | Supporting interpretation of source controls and population-target sensitivity |
| [`tables/supporting-saturation-policy.tex`](../jcim-overleaf/tables/supporting-saturation-policy.tex) | Supporting Tables S13–S14 with exact source-specific budgets and 50–95% target sensitivity |
| [`evaluation-protocol-appendix.tex`](../jcim-overleaf/evaluation-protocol-appendix.tex) | Detailed stream, clustering, tested-budget, and interpretation procedures |
| [`discussion.tex`](../jcim-overleaf/discussion.tex) | Separates marginal stopping from total state yield and states limitations |
| [`conclusions.tex`](../jcim-overleaf/conclusions.tex) | Carries the adaptive schedule into the closing paper claim |

No new main-paper figure was added for this closing analysis. The main presentation is
Table 6, with detailed tables in Supporting Information. The three figures embedded in
this documentation are direct outputs of the final step-41,054 rerun and are retained
for internal interpretation.

## 15. Final code and data provenance

The analysis was executed with RDKit 2026.03.5, 48 workers, and seed 20261125 using the
script at analysis commit
[`900b5a9`](https://github.com/YerevaNN/casf-benchmark/blob/900b5a9f5610ee4f0aef8c1a97428a870441fa76/scripts/analyze_casf_saturation_source_policies.py):

```bash
python scripts/analyze_casf_saturation_source_policies.py \
  --qwen-root /mnt/weka/mbedrosian/pharma_generation_analysis/v2_1p7b_coordtoken_step41054/casf_benchmark_runs/qwen_1p7b_v2_coordtoken_step41054_ref/generation/qwen_1p7b_v2_coordtoken_step41054_fixed \
  --output-dir <output-directory> \
  --workers 48
```

The run took 1,504.263 seconds. The compact paper archive is
[`jcim-overleaf/results-data/casf-saturation-policy/`](../jcim-overleaf/results-data/casf-saturation-policy/):

| File | Contents |
| --- | --- |
| [`README.md`](../jcim-overleaf/results-data/casf-saturation-policy/README.md) | Interpretation and reproduction command |
| [`metadata.json`](../jcim-overleaf/results-data/casf-saturation-policy/metadata.json) | Checkpoints, roots, seed, thresholds, budgets, source capacities, RDKit version, and elapsed time |
| [`per-ligand.csv`](../jcim-overleaf/results-data/casf-saturation-policy/per-ligand.csv) | All ligand × policy × tested-budget measurements |
| [`policy-summary.csv`](../jcim-overleaf/results-data/casf-saturation-policy/policy-summary.csv) | Bond-count and budget summaries |
| [`coverage-rules.csv`](../jcim-overleaf/results-data/casf-saturation-policy/coverage-rules.csv) | Exact source-specific stopping results at every population target |
| [`state-yield-at-900.csv`](../jcim-overleaf/results-data/casf-saturation-policy/state-yield-at-900.csv) | State yield and ongoing novelty at the common budget |
| [`retention-at-900.csv`](../jcim-overleaf/results-data/casf-saturation-policy/retention-at-900.csv) | Mixture/Qwen and LoQI/Qwen state-count ratios |
| [`workload.csv`](../jcim-overleaf/results-data/casf-saturation-policy/workload.csv) | Total attempted slots and reductions for all source policies and population targets |
| [`source-files.sha256`](../jcim-overleaf/results-data/casf-saturation-policy/source-files.sha256) | Integrity hashes for the archived source tables |

---

# Part II. Analyses that did not become the final paper experiment

## 16. Why the analysis began with recovery

The initial practical question was phrased in terms of the existing 1,000-conformer
caches:

> If 1,000 candidates recover a certain number of CASF ligands, how many randomly
> selected candidates are required to recover almost the same number?

That question is legitimate and directly tied to the paper’s established 0.75 Å
single-reference recovery endpoint. The first analyses therefore focused on recovery
of one selected CASF crystal pose. They did not initially measure the breadth or
redundancy of the generated ensemble.

### 16.1 Recovery and `recovered_at_1000`

A ligand is recovered at RMSD threshold `t` when at least one valid candidate is within
`t` of its selected crystal conformer. For a source with 1,000 candidate slots, let
`H_i` be the number of hit slots for ligand `i`. Invalid or missing candidates remain
non-hit slots.

For a random K-candidate subset drawn without replacement:

```text
P_i(recovered at K) = 1 - choose(1,000 - H_i, K) / choose(1,000, K)
```

`recovered_at_1000` is the number of ligands in an exact bond-count group that have
`H_i > 0`. It is a ligand count. It is not the number of conformers, not a percentage,
and not an average across Qwen and LoQI.

`K90`, `K95`, and `K99` are the smallest K retaining 90%, 95%, or 99% of that group’s
expected recovery at K=1,000. For example, if Qwen recovers 122 ligands in a bond-count
group with all 1,000 slots, K90 asks for the smallest K whose expected recovered count
is at least 109.8. It does not ask that each of the same 122 ligands individually have
a 90% hit probability.

The exact combinatorial calculation was preferred to repeated random subsampling
because it gives the finite-pool expectation without Monte Carlo noise.

## 17. Raw recovery-retention v1: the first range view

The first descriptive report used the user-proposed illustrative ranges 0–3, 4–6,
7–9, and 10+ and a central 0.75 Å / 90%-retention view. Qwen step 47,023 and LoQI were
kept separate.

| Illustrative range | Ligands | Qwen K90 | LoQI K90 | Qwen recovered at 1,000 | LoQI recovered at 1,000 |
| --- | ---: | ---: | ---: | ---: | ---: |
| 0–3 | 523 | 15 | 14 | 507 | 495 |
| 4–6 | 380 | 261 | 262 | 357 | 318 |
| 7–9 | 111 | 624 | 523 | 75 | 65 |
| 10+ | 30 | 705 | 461 | 8 | 8 |

These are pooled range-level minima, not averages of exact-count K values. The broad
ranges can hide important variation, especially inside 0–3 and 4–6. They were retained
as an exploratory display, not accepted as final tiers.

The complete report is
[`conformer_budget_retention_raw_v1/REPORT.md`](https://github.com/YerevaNN/casf-benchmark/blob/97806c9e68800f88876e87085daad81c591f166a/data/results/conformer_budget_retention_raw_v1/REPORT.md),
with [all tables](https://github.com/YerevaNN/casf-benchmark/tree/97806c9e68800f88876e87085daad81c591f166a/data/results/conformer_budget_retention_raw_v1/tables)
and [figures](https://github.com/YerevaNN/casf-benchmark/tree/97806c9e68800f88876e87085daad81c591f166a/data/results/conformer_budget_retention_raw_v1/figures).

## 18. Rounded recovery rule v1: 50/500/800/800

The next pass converted the central K90 results into an operational display rule. For
each illustrative range it took the largest exact-count requirement, then the larger
of the Qwen and LoQI requirements, enforced nondecreasing budgets, and rounded upward
to the nearest 50.

| Illustrative range | Qwen exact-count guardrail | LoQI exact-count guardrail | Rounded budget |
| --- | ---: | ---: | ---: |
| 0–3 | 40 | 37 | 50 |
| 4–6 | 425 | 456 | 500 |
| 7–9 | 795 | 545 | 800 |
| 10+ | 705 | 461 | 800 |

This rule used a mean 315.1 candidates per ligand and source, a 68.5% reduction from
1,000. Overall retention was 96.0% for Qwen and 95.4% for LoQI after conservative
source matching and rounding.

The rule was not retained because the ranges came from an example rather than from the
exact-count behavior, the output depended on conservative maximum-and-rounding steps,
and the endpoint still asked only whether one crystal-near conformer was found.

The complete report is
[`conformer_budget_retention_v1/REPORT.md`](https://github.com/YerevaNN/casf-benchmark/blob/97806c9e68800f88876e87085daad81c591f166a/data/results/conformer_budget_retention_v1/REPORT.md).

## 19. Raw recovery-retention v2: all bond counts, thresholds, and retention levels

The descriptive analysis was then stripped of policy choices:

- Qwen and LoQI remained separate;
- every observed exact strict rotatable-bond count was shown;
- no monotonic adjustment was applied;
- no rounding was applied;
- no final range was selected;
- 0.50, 0.75, and 1.00 Å were all reported; and
- K90, K95, and K99 were all calculated.

### 19.1 Exact 0.75 Å results

| RB | Ligands | Qwen recovered at 1,000 | Qwen K90 | Qwen K95 | Qwen K99 | LoQI recovered at 1,000 | LoQI K90 | LoQI K95 | LoQI K99 |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 55 | 52 | 1 | 1 | 1 | 52 | 1 | 1 | 1 |
| 1 | 111 | 106 | 4 | 6 | 17 | 106 | 3 | 6 | 24 |
| 2 | 177 | 172 | 9 | 17 | 192 | 172 | 17 | 43 | 264 |
| 3 | 180 | 177 | 40 | 91 | 554 | 165 | 37 | 110 | 503 |
| 4 | 148 | 141 | 116 | 240 | 645 | 133 | 120 | 348 | 853 |
| 5 | 131 | 122 | 287 | 518 | 874 | 103 | 228 | 474 | 838 |
| 6 | 101 | 94 | 425 | 638 | 912 | 82 | 456 | 666 | 921 |
| 7 | 54 | 38 | 377 | 600 | 908 | 36 | 545 | 751 | 949 |
| 8 | 41 | 30 | 722 | 849 | 968 | 24 | 495 | 689 | 925 |
| 9 | 16 | 7 | 795 | 892 | 978 | 5 | 507 | 751 | 951 |
| 10 | 11 | 4 | 746 | 849 | 963 | 3 | 626 | 731 | 878 |
| 11 | 8 | 1 | 438 | 527 | 683 | 1 | 225 | 282 | 399 |
| 12 | 5 | 3 | 701 | 851 | 970 | 3 | 273 | 381 | 584 |
| 13 | 4 | 0 | — | — | — | 0 | — | — | — |
| 14 | 1 | 0 | — | — | — | 1 | 369 | 450 | 601 |
| 17 | 1 | 0 | — | — | — | 0 | — | — | — |

High-bond-count rows are sparse and can return apparently irregular K values. A K
based on one recovered ligand should not be interpreted as a stable population rule.
Absolute recovery at 1,000 must always be read beside retention.

### 19.2 Threshold dependence at K90

| Range | Qwen K90 at 0.50 Å | Qwen K90 at 0.75 Å | Qwen K90 at 1.00 Å | LoQI K90 at 0.50 Å | LoQI K90 at 0.75 Å | LoQI K90 at 1.00 Å |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 0–3 | 46 | 15 | 6 | 44 | 14 | 6 |
| 4–6 | 512 | 261 | 86 | 408 | 262 | 113 |
| 7–9 | 794 | 624 | 353 | 725 | 523 | 398 |
| 10+ | 900 | 705 | 593 | 900 | 461 | 357 |

The threshold is a scientific resolution choice, not a tuning parameter to be averaged
away. The full exact-count tables for all three thresholds and all three retention
levels are in
[`minimum_budget_by_exact_rb.csv`](https://github.com/YerevaNN/casf-benchmark/blob/97806c9e68800f88876e87085daad81c591f166a/data/results/conformer_budget_retention_raw_v2/tables/minimum_budget_by_exact_rb.csv).
The full report, figures, continuous curves, frozen configuration, and hashes are in
[`conformer_budget_retention_raw_v2/`](https://github.com/YerevaNN/casf-benchmark/tree/97806c9e68800f88876e87085daad81c591f166a/data/results/conformer_budget_retention_raw_v2).

## 20. Formal recovery-noninferiority policy

The analysis was next made more conventionally statistical. Uniform 1,000 was treated
as the reference policy. Reduced policies were permitted only when the one-sided 95%
ligand-bootstrap upper confidence bound on the paired loss in mean 0.75 Å recovery was
no greater than one percentage point.

The policy class used only strict rotatable bonds, required nondecreasing budgets, kept
1,000 for the highest-flexibility interval, and allowed at most three tiers. Five-fold
Bemis–Murcko scaffold cross-validation was used, followed by a 200-refit ligand
bootstrap stability analysis.

### 20.1 Selected recovery rule

```text
if strict_rotatable_bonds <= 3:
    cached_candidate_budget = 100
else:
    cached_candidate_budget = 1000
```

| Quantity | Result |
| --- | ---: |
| Mean budget | 549.14 |
| Total candidates over 1,044 ligands | 573,300 |
| Reduction versus uniform 1,000 | 45.09% |
| Expected 0.75 Å recovery | 90.13% |
| Uniform-1,000 recovery | 90.70% |
| Paired loss | 0.57 percentage point |
| One-sided 95% upper bound on loss | 0.83 percentage point |
| Prespecified 1-point requirement | Passed |

### 20.2 Policy frontier

| Policy | Mean budget | Recovery | Loss vs 1,000 | One-sided 95% upper bound | Passes 1 point? |
| --- | ---: | ---: | ---: | ---: | --- |
| Dynamic `max(1, -20 + 22 × RB)` | 66.4 | 78.80% | 11.90 points | 12.98 points | No |
| Uniform 100 | 100.0 | 80.61% | 10.09 points | 11.20 points | No |
| Oracle, unattainable | 160.1 | 90.01% | 0.69 point | 0.71 point | Yes |
| Uniform 250 | 250.0 | 85.38% | 5.33 points | 6.04 points | No |
| Prespecified 100/500/1,000 | 257.3 | 86.95% | 3.75 points | 4.34 points | No |
| Uniform 500 | 500.0 | 88.24% | 2.46 points | 2.84 points | No |
| Continuous three-tier fit | 542.5 | 90.17% | 0.54 point | 0.75 point | Yes |
| Selected two-tier rule | 549.1 | 90.13% | 0.57 point | 0.83 point | Yes |
| Uniform 750 | 750.0 | 89.72% | 0.98 point | 1.14 points | No |
| Uniform 1,000 | 1,000.0 | 90.70% | 0 | 0 | Yes |

The continuous three-tier fit was RB ≤3: 200, RB 4: 600, and otherwise 1,000.
Although its full-data result was slightly more efficient, held-out loss was less
stable: the two-tier cross-validated upper bound was 0.86 point, whereas the three-tier
bound was 1.16 points. Across 200 bootstrap refits, the two-tier cutpoint was 3 in 157
and 4 in 43; the low-tier budget 5th/50th/95th percentiles were 100/100/300 after
upward rounding.

### 20.3 Sensitivity and external transfer

The selected recovery rule was not robust to every prespecified sensitivity:

- at 0.75 Å, 50:50 and 75:25 mixtures passed the one-point margin;
- pure Qwen and pure LoQI did not pass the one-point margin;
- at 0.50 Å, none of the four source/allocation settings passed;
- no setting passed the stricter 0.5-point margin.

On PLINDER-22 and ATC48, the primary individual-ligand pharmacophore losses were 0.68
and 0.45 percentage point, with upper bounds of 1.38 and 0.96 points. Those transfer
checks used the panels’ step-41,054 Qwen caches rather than the step-47,023 CASF source,
so they were explicitly labeled checkpoint-transfer sensitivities, not exact source
validation.

The complete report and data are in
[`conformer_budget_heuristic_v1/`](https://github.com/YerevaNN/casf-benchmark/tree/97806c9e68800f88876e87085daad81c591f166a/data/results/conformer_budget_heuristic_v1).
The implementation is
[`analyze_conformer_budget_policy.py`](https://github.com/YerevaNN/casf-benchmark/blob/97806c9e68800f88876e87085daad81c591f166a/src/casf_benchmark/cli/analyze_conformer_budget_policy.py),
with a
[`frozen configuration`](https://github.com/YerevaNN/casf-benchmark/blob/97806c9e68800f88876e87085daad81c591f166a/src/casf_benchmark/config/conformer_budget_policy.yaml)
and
[`focused tests`](https://github.com/YerevaNN/casf-benchmark/blob/97806c9e68800f88876e87085daad81c591f166a/tests/test_conformer_budget_policy.py).

## 21. Why the recovery policy did not become the paper endpoint

The recovery rule is mathematically coherent for its question, but it does not answer
the paper’s central dataset-design question.

Recovery asks:

> Did the library contain at least one conformer close to the selected crystal pose?

The proposed conformer dataset is intended to cover geometric space without spending
most of its budget on duplicates. For that purpose, the more relevant question is:

> Does another block of generation continue to add geometrically distinct structures?

A rigid ligand can achieve one-hit recovery quickly while still producing the same
geometry hundreds of times. Conversely, a flexible ligand can continue adding many
new geometries even when none is close to the one selected CASF crystal pose. CASF has
only one selected reference per ligand, so a one-hit endpoint is especially narrow as
a proxy for ensemble breadth.

The formal recovery rule was therefore retained as a useful supporting analysis but
not used as the paper’s budget-selection argument.

## 22. Why “number of hits among K” was also insufficient

An intermediate idea was to replace the binary at-least-one-hit endpoint with hit
multiplicity: for example, among 500 selected conformers, count whether 1, 10, or 30 are
within the RMSD threshold of the reference.

This distinguishes a barely recovered ligand from one with many crystal-near samples,
but it still concentrates on one known pose. Thirty hits can be thirty near-duplicates.
Hit count therefore measures density around the selected reference, not coverage of the
generated geometric landscape. Because the paper’s “moat” is geometrical diversity
rather than energy-minimized duplication, this perspective was not adopted as the
budget endpoint.

## 23. First geometric-novelty experiment: 75:25 and step 47,023

The analysis then switched to marginal geometric novelty. The first version used the
then-current 75:25 Qwen/LoQI mixture and the step-47,023 Qwen pool. It evaluated every
exact bond count at three state resolutions: 0.50, 0.75, and 1.00 Å.

Using the initial interpolated-75th-percentile wording and a cutoff of five new states
in the next 100 slots, the merged rules were:

| State threshold | Data-derived tiers | Total slots | Reduction vs uniform 1,000 |
| --- | --- | ---: | ---: |
| 0.50 Å | RB 0–1: 10; RB 2: 125; RB ≥3: 1,000 cap | 724,785 | 30.58% |
| 0.75 Å | RB 0–2: 10; RB 3: 150; RB 4: 800; RB ≥5: 1,000 cap | 521,830 | 50.02% |
| 1.00 Å | RB 0–3: 20; RB 4: 175; RB 5–6: 700; RB ≥7: 1,000 cap | 339,760 | 67.46% |

The threshold dependence is expected. A 1.00 Å definition merges finer geometric
changes and appears to saturate early; a 0.50 Å definition counts smaller differences
and therefore continues to find novelty much longer.

The complete superseded report is
[`casf_geometric_saturation_v2/REPORT.md`](https://github.com/YerevaNN/casf-benchmark/blob/97806c9e68800f88876e87085daad81c591f166a/data/results/casf_geometric_saturation_v2/REPORT.md),
with [figures](https://github.com/YerevaNN/casf-benchmark/tree/97806c9e68800f88876e87085daad81c591f166a/data/results/casf_geometric_saturation_v2/figures)
and [machine-readable tables](https://github.com/YerevaNN/casf-benchmark/tree/97806c9e68800f88876e87085daad81c591f166a/data/results/casf_geometric_saturation_v2/tables).

## 24. Sensitivity to five states, 100 slots, and the 75th percentile

The choices “five states,” “next 100 slots,” and “75% of ligands” were challenged
directly rather than treated as self-evident.

### 24.1 Look-ahead window

At fixed five new states per 100 attempted slots, the 75:25 step-47,023 result was:

| Strict RB | 50-slot window | 100-slot window | 200-slot window |
| ---: | ---: | ---: | ---: |
| 0 | 10 | 10 | 10 |
| 1 | 10 | 10 | 10 |
| 2 | 30 | 10 | 10 |
| 3 | 200 | 150 | 80 |
| 4 | 900 | 800 | 800 |
| ≥5 | >1,000 | >1,000 | >1,000 |

The corresponding production-cap workload reductions were 47.40%, 50.02%, and
51.22%. The 100-slot choice was not uniquely favorable; it lay between the shorter
and longer windows.

### 24.2 Allowable novelty

At a fixed 100-slot window:

| Strict RB | 2.5 new states/100 | 5 new states/100 | 10 new states/100 |
| ---: | ---: | ---: | ---: |
| 0 | 10 | 10 | 10 |
| 1 | 10 | 10 | 10 |
| 2 | 40 | 10 | 10 |
| 3 | 400 | 150 | 40 |
| 4 | >1,000 | 800 | 400 |
| ≥5 | >1,000 | >1,000 | >1,000 |

The cutoff was more consequential than the window. Workload reductions were 42.36%,
50.02%, and 57.58% under the three settings.

### 24.3 Direct coverage versus interpolated percentile

At RB 3 and K=100, exactly 135 of 180 ligands—75.0%—added at most five states. An
interpolated 75th percentile was 5.25 and therefore rejected K=100, returning K=150.
The rule was consequently rewritten in direct language: at least 75% of ligands must
pass. This matched the intended scientific statement and avoided an interpolation
artifact.

For the 75:25 step-47,023 stream, direct population targets gave:

| Strict RB | 50% pass | 75% pass | 80% pass | 90% pass | 95% pass |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 10 | 10 | 10 | 10 | 10 |
| 1 | 10 | 10 | 10 | 10 | 20 |
| 2 | 10 | 10 | 10 | 40 | 125 |
| 3 | 20 | 100 | 175 | 450 | >1,000 |
| 4 | 250 | 800 | >1,000 | >1,000 | >1,000 |
| 5 | 600 | >1,000 | >1,000 | >1,000 | >1,000 |
| ≥6 | >1,000 | >1,000 | >1,000 | >1,000 | >1,000 |

This is why the paper describes 75% as an operating choice. The sensitivity report is
[`casf_geometric_saturation_parameter_sensitivity_v1/REPORT.md`](https://github.com/YerevaNN/casf-benchmark/blob/97806c9e68800f88876e87085daad81c591f166a/data/results/casf_geometric_saturation_parameter_sensitivity_v1/REPORT.md),
with full [parameter tables](https://github.com/YerevaNN/casf-benchmark/tree/97806c9e68800f88876e87085daad81c591f166a/data/results/casf_geometric_saturation_parameter_sensitivity_v1/tables)
and [heatmaps](https://github.com/YerevaNN/casf-benchmark/tree/97806c9e68800f88876e87085daad81c591f166a/data/results/casf_geometric_saturation_parameter_sensitivity_v1/figures).

## 25. Source-separated 90:10 experiment with the old checkpoint

After 90:10 was chosen as the intended production mixture, the saturation analysis was
redone for three policies separately:

- Qwen only;
- LoQI only; and
- 90% Qwen + 10% LoQI.

This was essential because a small stopping budget can mean either efficient coverage
or low state yield. The common-budget comparison supplied the missing denominator.

With step-47,023 Qwen, the 90:10 central result was:

| Strict RB | Old 90:10 stopping budget |
| --- | ---: |
| 0–2 | 10 |
| 3 | 125 |
| 4 | 900 |
| ≥5 | 1,000 cap; criterion not met |

This required 532,130 slots, 49.03% fewer than uniform 1,000. At 900 slots, the 90:10
mixture retained a median 99.08% of the Qwen state count with an interquartile range of
95.24–100.00%; LoQI retained a median 37.45%. The mixture had more states than Qwen for
184 ligands, the same for 319, and fewer for 541.

The complete old-checkpoint internal report is
[`INTERNAL_MEETING_REPORT.md`](https://github.com/YerevaNN/casf-benchmark/blob/900b5a9f5610ee4f0aef8c1a97428a870441fa76/data/results/casf_geometric_saturation_v2/INTERNAL_MEETING_REPORT.md).
The source-policy tables and figures are in
[`casf_geometric_saturation_source_policies_v1/`](https://github.com/YerevaNN/casf-benchmark/tree/900b5a9f5610ee4f0aef8c1a97428a870441fa76/data/results/casf_geometric_saturation_source_policies_v1).

This result was suitable for internal discussion but could not be placed in the updated
paper because its Qwen pool did not match the paper’s primary Qwen checkpoint.

## 26. Checkpoint correction: exactly what changed

Only the Qwen source pool changed in the final rerun. The following were held fixed:

- all 1,044 selected CASF ligands;
- the deduplication manifest;
- the LoQI pool;
- Qwen-only, LoQI-only, and 90:10 policy definitions;
- nine-Qwen/one-LoQI block construction;
- 0.75 Å state threshold;
- five-state cutoff;
- next-100-slot look-ahead;
- direct 75% population target;
- sustained-passing requirement;
- tested budget grid;
- production cap of 1,000;
- seed 20261125; and
- RDKit 2026.03.5.

| Quantity | Old exploratory result | Final paper result |
| --- | ---: | ---: |
| Qwen checkpoint | `qwen_1p7b_fsq_bigdata_step47023` | `qwen_1p7b_v2_coordtoken_step41054` |
| 90:10 RB 0–2 | 10 | 10 |
| 90:10 RB 3 | 125 | 90 |
| 90:10 RB 4 | 900 | 700 |
| 90:10 RB ≥5 | 1,000 cap | 1,000 cap |
| Total slots | 532,130 | 496,230 |
| Reduction vs uniform 1,000 | 49.03% | 52.47% |
| Median 90:10/Qwen states at 900 | 99.08% | 100.00% |
| Median LoQI/Qwen states at 900 | 37.45% | 41.26% |

The exact Qwen-only central rule also changed: old step 47,023 returned 10 for RB 0–2,
150 for RB 3, and >900 for RB ≥4; step 41,054 returned 10, 10, 20, 90, and 700 for
RB 0, 1, 2, 3, and 4, with RB ≥5 unresolved by 900.

These differences should not be summarized as “the new checkpoint is better.” The
experiment measures one order-dependent marginal-novelty outcome and total state yield,
not overall model quality. The correction was required for provenance: the paper could
not silently combine its step-41,054 benchmark/allocation results with a step-47,023
budget analysis.

## 27. Other ideas deliberately not used as final evidence

### 27.1 Fixed three-range or four-range bins

Ranges such as 0–3, 4–6, 7–9, and 10+ were useful for explaining early recovery tables,
but they were examples rather than data-derived boundaries. The final analysis therefore
evaluated every exact bond count first and merged only identical operational outcomes.

### 27.2 Forced monotonicity and unexplained rounding

The raw retention reports intentionally show exact integer minima with no smoothing.
The rounded 50/500/800/800 rule demonstrated how a convenient policy could be built,
but the rounding and range guardrails obscured the direct data. The final novelty rule
reports only tested budgets and explains every merge.

### 27.3 A combined coverage–diversity score

No weighted score was constructed to collapse recovery, pharmacophore coverage,
geometric state yield, runtime, and validity into one number. Such a score would require
arbitrary weights and could make 90:10 appear more precisely optimal than the evidence
supports.

### 27.4 Generation time as a 90:10 justification

A simple relative-cost scenario was discussed elsewhere, but no hardware-matched timing
experiment was performed. It was excluded from both the allocation claim and the
adaptive-budget derivation.

### 27.5 Calling the result complete conformational-space saturation

The final language is “marginal geometric novelty” and “generator-accessible geometry.”
CASF provides one selected experimental pose per ligand, the state resolution is
declared by RMSD, and only existing Qwen/LoQI pools are observed. The analysis cannot
prove that the whole physical conformational space is saturated.

---

# Part III. Reproducibility map and validation

## 28. Analysis code

| Purpose | Code |
| --- | --- |
| Exact recovery curves, K90/K95/K99, and retention figures | [`analyze_conformer_budget_retention.py`](https://github.com/YerevaNN/casf-benchmark/blob/97806c9e68800f88876e87085daad81c591f166a/src/casf_benchmark/cli/analyze_conformer_budget_retention.py) |
| Recovery noninferiority, scaffold CV, bootstrap, and external checks | [`analyze_conformer_budget_policy.py`](https://github.com/YerevaNN/casf-benchmark/blob/97806c9e68800f88876e87085daad81c591f166a/src/casf_benchmark/cli/analyze_conformer_budget_policy.py) |
| Initial 75:25 online geometric novelty | [`analyze_casf_geometric_saturation.py`](https://github.com/YerevaNN/casf-benchmark/blob/900b5a9f5610ee4f0aef8c1a97428a870441fa76/scripts/analyze_casf_geometric_saturation.py) |
| Window/cutoff sensitivity | [`analyze_casf_saturation_parameter_sensitivity.py`](https://github.com/YerevaNN/casf-benchmark/blob/900b5a9f5610ee4f0aef8c1a97428a870441fa76/scripts/analyze_casf_saturation_parameter_sensitivity.py) |
| Direct population-target sensitivity | [`analyze_casf_saturation_coverage_sensitivity.py`](https://github.com/YerevaNN/casf-benchmark/blob/900b5a9f5610ee4f0aef8c1a97428a870441fa76/scripts/analyze_casf_saturation_coverage_sensitivity.py) |
| Qwen-only, LoQI-only, and 90:10 source policies; final rerun | [`analyze_casf_saturation_source_policies.py`](https://github.com/YerevaNN/casf-benchmark/blob/900b5a9f5610ee4f0aef8c1a97428a870441fa76/scripts/analyze_casf_saturation_source_policies.py) |
| Internal-meeting figures for initial novelty analysis | [`build_casf_saturation_meeting_figures.py`](https://github.com/YerevaNN/casf-benchmark/blob/900b5a9f5610ee4f0aef8c1a97428a870441fa76/scripts/build_casf_saturation_meeting_figures.py) |

## 29. Experiment archives

| Namespace | What it preserves |
| --- | --- |
| [`conformer_budget_retention_raw_v1`](https://github.com/YerevaNN/casf-benchmark/tree/97806c9e68800f88876e87085daad81c591f166a/data/results/conformer_budget_retention_raw_v1) | First source-separated K90 report and illustrative ranges |
| [`conformer_budget_retention_v1`](https://github.com/YerevaNN/casf-benchmark/tree/97806c9e68800f88876e87085daad81c591f166a/data/results/conformer_budget_retention_v1) | Rounded 50/500/800/800 operational rule |
| [`conformer_budget_retention_raw_v2`](https://github.com/YerevaNN/casf-benchmark/tree/97806c9e68800f88876e87085daad81c591f166a/data/results/conformer_budget_retention_raw_v2) | All exact K90/K95/K99 results at 0.50/0.75/1.00 Å |
| [`conformer_budget_heuristic_v1`](https://github.com/YerevaNN/casf-benchmark/tree/97806c9e68800f88876e87085daad81c591f166a/data/results/conformer_budget_heuristic_v1) | Noninferiority policy, CV, bootstrap, transfer checks, figures, hashes |
| [`casf_geometric_saturation_v2`](https://github.com/YerevaNN/casf-benchmark/tree/900b5a9f5610ee4f0aef8c1a97428a870441fa76/data/results/casf_geometric_saturation_v2) | Initial 75:25 novelty report, meeting brief, tables, and figures |
| [`casf_geometric_saturation_parameter_sensitivity_v1`](https://github.com/YerevaNN/casf-benchmark/tree/900b5a9f5610ee4f0aef8c1a97428a870441fa76/data/results/casf_geometric_saturation_parameter_sensitivity_v1) | Window, cutoff, and population-target sensitivities |
| [`casf_geometric_saturation_source_policies_v1`](https://github.com/YerevaNN/casf-benchmark/tree/900b5a9f5610ee4f0aef8c1a97428a870441fa76/data/results/casf_geometric_saturation_source_policies_v1) | Old-checkpoint Qwen/LoQI/90:10 comparison |
| [`casf-saturation-policy`](../jcim-overleaf/results-data/casf-saturation-policy) | Final checkpoint-matched paper archive |

Each exploratory recovery namespace contains a frozen YAML configuration and a
`run_status.json` with exact input and output SHA-256 hashes. The final paper archive
contains its metadata and an additional `source-files.sha256` manifest.

## 30. Validation performed

For the archived recovery code, the focused tests cover:

- exactly one selected row per frozen ligand identity;
- the exact finite-population hit probability against direct combinations;
- invalid slots remaining in the denominator;
- independent-source mixture arithmetic;
- equal ligand weighting rather than weighting by query count;
- deterministic descriptors and scaffold folds;
- monotonic policy budgets and the high-tier ceiling;
- generation-manifest selection;
- K-retention relative to full-pool recovery; and
- undefined K when a group has no full-pool recoveries.

All 10 focused tests passed at archive commit
[`97806c9`](https://github.com/YerevaNN/casf-benchmark/commit/97806c9e68800f88876e87085daad81c591f166a).

For the saturation branch before the checkpoint correction, 185 tests passed and four
were skipped after linking the three dashboard assets required by two asset-dependent
tests. The final paper integration additionally verified:

- the archived SHA-256 manifest;
- exact manuscript numbers against the archived CSVs;
- all new TeX references and unique labels;
- Supporting Information inventory counts;
- allocation and Qwen-v2 data verifiers; and
- whitespace integrity with `git diff --check`.

No PDF was compiled as part of the paper update, following the repository instruction
not to compile locally unless explicitly requested.

## 31. Final decision trail

| Commit | Decision recorded |
| --- | --- |
| [`fc5a9dc`](https://github.com/YerevaNN/casf-benchmark/commit/fc5a9dc07bd5374ccf43078f92cf3b9af40cddfd) | Added the 75:25 geometric-novelty analysis and internal figures |
| [`a1bbb1f`](https://github.com/YerevaNN/casf-benchmark/commit/a1bbb1f6d14e681445a8d44d55a7f90301960048) | Added window, novelty-cutoff, and population-target sensitivities |
| [`900b5a9`](https://github.com/YerevaNN/casf-benchmark/commit/900b5a9f5610ee4f0aef8c1a97428a870441fa76) | Reframed the analysis around separate Qwen, LoQI, and 90:10 streams |
| [`97806c9`](https://github.com/YerevaNN/casf-benchmark/commit/97806c9e68800f88876e87085daad81c591f166a) | Publicly archived all earlier recovery-budget analyses, configs, figures, and tests |
| [`090f2a5`](https://github.com/YerevaNN/casf-benchmark-paper/commit/090f2a595f0589d5d17fca49c6a1ad50a606afba) | Reran with step 41,054, archived final evidence, and integrated the adaptive policy throughout the manuscript |

## 32. Bottom line

The final paper does not say that 90% recovery determines the conformer budget, that a
single recovered pose is enough, or that 1,000 conformers saturate all flexible
ligands. The final argument is narrower and better aligned with the dataset goal:

1. Qwen and LoQI are complementary learned sources.
2. PLINDER-22 shows a high-budget allocation plateau; 90:10 is carried forward as a
   Qwen-heavy breadth-preserving point, not a unique optimum.
3. On 1,044 CASF ligands, continued generation becomes rapidly redundant for rigid
   ligands but remains productive for flexible ligands.
4. Under one declared 0.75 Å / five-state / next-100 / 75%-of-ligands operating rule,
   the checkpoint-matched 90:10 budgets are 10, 90, 700, and a 1,000-slot cap for RB
   0–2, 3, 4, and ≥5.
5. This schedule uses 496,230 rather than 1,044,000 attempted slots on the CASF
   composition, a 52.47% reduction.
6. The high-flexibility cap is conservative because saturation was not demonstrated,
   and the complete result is a practical heuristic for generator-accessible geometry,
   not a universal law of conformational space.
