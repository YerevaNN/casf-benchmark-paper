# Pharmacophore allocation study: complete experimental and manuscript record

**Status:** internal research documentation  
**Document date:** 3 December 2026  
**Paper repository:** [YerevaNN/casf-benchmark-paper](https://github.com/YerevaNN/casf-benchmark-paper)  
**Analysis repository:** [YerevaNN/casf-benchmark](https://github.com/YerevaNN/casf-benchmark)

This document records the pharmacophore and generator-allocation work developed during
the manuscript discussion. It starts with the final experiment and interpretation that
were placed in the paper. It then records the completed analyses that were not retained
in the manuscript, the sensitivity analyses that were retained only in Supporting
Information, and the ideas that were discussed but not treated as evidence.

The purpose is reproducibility and decision traceability. It is not a second manuscript,
and the numerical source of truth remains the archived CSV and JSON files linked below.

## 1. Status at a glance

| Study or analysis | Completion status | Manuscript status |
| --- | --- | --- |
| PLINDER-22 four-family CDPKit allocation study | Complete; 22/22 screening and diversity shards, zero failed shards | **Final paper experiment** |
| Full four-family grid, validity accounting, paired contrasts, and query examples | Complete | Supporting Information |
| PLINDER-22 three-pose shared-query variants, breadth/density analysis, native-compatibility checks, and molecule-wise mixture analysis | Complete | Not included in the paper |
| ATC48 four-family CDPKit replication | Complete; 48/48 screening and diversity shards | Not included in the paper |
| Earlier PLINDER-22 Pharmit protein-contact pilot | Complete | Replaced and removed from the paper |
| Earlier ATC48 Pharmit protein-contact extension | Complete | Replaced and removed from the paper |
| Seven-recipe protein-contact dataset experiment on PLINDER-22 and ATC48 | Complete | Not included in the final paper |
| Simple Qwen-versus-LoQI generation-time scenario | Calculated from an explicit 1:2 cost assumption; not measured | Internal discussion only |
| Initial 18-recipe experiment including FlowR | Frozen and partially executed; cancelled after the FlowR protocol audit | Not evidence used in the paper |
| Additional arbitrary mixture ratios such as 60:40 | Deliberately not run | Not applicable |
| Hardware-matched Qwen/LoQI throughput benchmark | Not run | Explicit manuscript limitation |

The final manuscript change was committed as
[`a05c1f8`](https://github.com/YerevaNN/casf-benchmark-paper/commit/a05c1f8bbe42afb904791abefc2be69cc995339a).
The earlier protein-contact study entered the manuscript in
[`936a227`](https://github.com/YerevaNN/casf-benchmark-paper/commit/936a227),
and the four-family allocation experiment was first added in
[`a0365ca`](https://github.com/YerevaNN/casf-benchmark-paper/commit/a0365ca).
The intervening commits changed the scientific emphasis from an assumed 50:50 choice
to an evidence-calibrated allocation plateau, added diversity, exposed 75:25 and 90:10,
and finally removed the superseded experiment.

### 1.1 Decision trail during manuscript development

| Commit | Main decision recorded |
| --- | --- |
| [`936a227`](https://github.com/YerevaNN/casf-benchmark-paper/commit/936a227) | Added the original PLINDER protein-contact experiment and ATC48 extension |
| [`a0365ca`](https://github.com/YerevaNN/casf-benchmark-paper/commit/a0365ca) | Added the four-family PLINDER allocation experiment as a second closing analysis |
| [`f1bb99a`](https://github.com/YerevaNN/casf-benchmark-paper/commit/f1bb99a) | Reframed allocation around ligand-only evidence; protein-informed queries became secondary |
| [`4f2ab24`](https://github.com/YerevaNN/casf-benchmark-paper/commit/4f2ab24) | Restored geometric diversity to the allocation decision |
| [`c798c3d`](https://github.com/YerevaNN/casf-benchmark-paper/commit/c798c3d) | Added 75:25 to the main comparisons instead of showing it only for diversity |
| [`fccae76`](https://github.com/YerevaNN/casf-benchmark-paper/commit/fccae76) | Softened the 50:50 recommendation and corrected cached-budget language |
| [`9c686ee`](https://github.com/YerevaNN/casf-benchmark-paper/commit/9c686ee) | Aligned the abstract, discussion, conclusions, and method scope with the uncertainty |
| [`dc85224`](https://github.com/YerevaNN/casf-benchmark-paper/commit/dc85224) | Added the inclusive internal laboratory report and its figures |
| [`67bc845`](https://github.com/YerevaNN/casf-benchmark-paper/commit/67bc845) | Simplified internal tables and kept hard tasks separate rather than averaging them |
| [`a05c1f8`](https://github.com/YerevaNN/casf-benchmark-paper/commit/a05c1f8bbe42afb904791abefc2be69cc995339a) | Added 90:10, replaced the older manuscript experiment, and finalized the allocation-plateau interpretation |

This sequence is important because the final story was not chosen first and then
back-filled with results. The recommendation became weaker and more conditional as
the 75:25 and 90:10 evidence, diversity results, ATC48 checks, and paired uncertainty
were examined.

---

# Part I. Final experiment used in the paper

## 2. Scientific question

The final experiment asks:

> Given fixed-size cached conformer libraries, how should candidate slots be allocated
> between Qwen and LoQI if the goal is a reusable, protein-agnostic conformer resource?

The structural benchmark had already established complementary behavior. Qwen was
broader and improved strongly with larger candidate budgets; LoQI placed more samples
near observed bound geometries and was more efficient at small budgets. The allocation
experiment was designed to determine whether a fixed mixture preserved useful behavior
from both sources and whether either a pure source or a fixed ratio was defensible for
production.

The final paper does **not** claim that 50:50, 75:25, or 90:10 is uniquely optimal.
The strongest result is the separation of the learned libraries from RDKit. Among the
three displayed Qwen/LoQI mixtures, high-budget shared-ligand coverage forms a plateau;
diversity then distinguishes balanced from Qwen-heavy policies.

## 3. Why shared-ligand coverage became the primary endpoint

All generators receive a ligand identity and no protein structure. Protein-derived
queries are still legitimate after-the-fact evaluations: they ask whether a generated
library contains feature arrangements relevant to known binding sites. They are not,
however, the cleanest basis for choosing a general protein-agnostic production policy.

The final hierarchy was therefore:

1. **Shared ligand — primary.** It measures a ligand-feature arrangement supported
   across multiple experimental poses of the same ligand, without using protein
   information to define the final arrangement.
2. **Individual ligand — corroborating.** It tests pose-specific ligand-feature
   arrangements and remains protein independent.
3. **Individual interaction — secondary.** It keeps ligand features selected by one
   protein–ligand complex.
4. **Shared protein — secondary.** It retains interaction features after aligning
   multiple protein sites.

This distinction resolved an important framing issue from the discussion. “The generator
does not receive a protein” is not, by itself, a reason to exclude protein-informed
evaluation. The reason for leading with shared ligand is narrower: it is the endpoint
most directly aligned with a reusable target-independent library.

## 4. The four query families in simple language

A query is a three-dimensional checklist of chemical feature types and positions. For
example, it may require an aromatic center, one donor, and several acceptors at specified
relative locations. A conformer covers the query if it contains a type-compatible set of
features that can be placed within the positional tolerance.

| Family | Construction | Intuitive question |
| --- | --- | --- |
| Individual ligand | Perceive features from one experimental ligand pose | Can a generated conformer reproduce this pose-specific ligand arrangement? |
| Shared ligand | Align multiple poses by ligand features and retain the supported feature core | Can it reproduce an arrangement that recurs across structures of the same ligand? |
| Individual interaction | Start from one complex and retain ligand features selected by protein contacts | Can it reproduce the contact-relevant features from this complex? |
| Shared protein | Align pocket Cα atoms, transform interaction features into the common protein frame, and retain supported features | Can it reproduce interaction features recurring across aligned binding sites? |

Representative constructions are archived in
[`cdpkit-query-family-examples.pdf`](../jcim-overleaf/figures/supporting/cdpkit-query-family-examples.pdf).

For individual families, up to six poses per ligand were selected deterministically
across PDB entries and native conformational clusters. The primary shared construction
used two construction PDB entries, required support in both, and evaluated against a
held-out PDB entry. Three-construction-entry variants with all-support and two-of-three
support were also executed as sensitivity analyses.

CDPKit may translate and rotate a conformer as a rigid body to align it with a query.
It does **not** rotate internal bonds, optimize coordinates, or otherwise change the
internal conformation during matching.

## 5. Frozen experimental variables

| Variable | Final value |
| --- | --- |
| Panel | 22 PLINDER ligand identities; 1,067 cleaned experimental references |
| Backend | CDPKit 1.3.0, revision `a8c798572f28eefd564b020621e514909b5552d8` |
| Features | Position-only; directions and exclusion volumes disabled; extra candidate features allowed |
| Sources | Qwen, LoQI, RDKit raw, RDKit minimized |
| Fixed allocations | Qwen/LoQI 90:10, 75:25, 50:50, and 25:75 |
| Cached-conformer budgets | 20, 100, 500, and 1,000 |
| Feature rules | 3/3, 4/4, 5/5, 6/6, 4/5, 5/6, and the full available hypothesis |
| Positional tolerances | 0.5, 0.75, and 1.0 Å |
| Query-subset cap | Five deterministic non-collinear subsets per requirement; seed 20261118 |
| Primary paper cell | Shared ligand, 6/6 required features, 0.5 Å |
| Validity | CDPKit match, PoseBusters pass, stored-graph identity pass, coordinate-derived identity pass |
| Replacement | None; rejected cached entries consume budget |
| Diversity | 20 fixed draws per allocation/budget; symmetry-aware heavy-atom RMSD clustering at 0.5 and 1.0 Å |
| Uncertainty | 5,000 molecule-level bootstrap resamples; exploratory and unadjusted for the grid |

The complete analysis contains 57,459 unique query contents from 809 parent
hypotheses. The primary aggregate grid has

`4 families × 7 feature rules × 3 radii × 8 recipes × 4 budgets = 2,688 cells`.

These 2,688 cells are not 2,688 independent experiments. The same molecules, parents,
queries, and conformer pools recur across settings. The full grid is retained to show
the effect of task difficulty and avoid reporting only favorable cells.

### 5.1 Realized query scope

| Family | All queries | Parent hypotheses | Molecules with any query | Hard-cell queries | Hard-cell molecules |
| --- | ---: | ---: | ---: | ---: | ---: |
| Individual ligand | 11,430 | 132 | 22 | 612 | 21 |
| Shared ligand | 26,388 | 318 | 20 | 601 | 19 |
| Individual interaction | 7,191 | 132 | 22 | 271 | 18 |
| Shared protein | 12,450 | 227 | 18 | 186 | 11 |

The smaller shared-family denominators reflect construction and held-out-reference
availability, not generator failures.

## 6. Budget and coverage semantics

The word “budget” refers to cached conformer entries assigned to a source. It does not
mean raw decoding attempts and does not guarantee that every assigned entry passes the
downstream validity gates.

At budget 1,000:

- Qwen uses 1,000 cached Qwen entries.
- LoQI uses 1,000 cached LoQI entries.
- 90:10 uses 900 Qwen and 100 LoQI entries.
- 75:25 uses 750 Qwen and 250 LoQI entries.
- 50:50 uses 500 Qwen and 500 LoQI entries.
- 25:75 uses 250 Qwen and 750 LoQI entries.

For a source cache with size `N = 1,000`, `h` valid query matches, and quota `n`,
the exact no-hit probability is `C(N-h, n) / C(N, n)`, where `C` is the binomial
coefficient.

Coverage is one minus the no-hit probability. For a mixture, the source-specific no-hit
probabilities are multiplied because each source quota is sampled independently without
replacement. This yields an exact expected coverage for a random fixed-quota library;
it is not the result of selecting the best conformers after examining the queries.

Aggregation proceeds in the following order:

1. subset variants within a parent hypothesis;
2. parents or held-out folds within a molecule;
3. equal weighting across molecules.

Thus, a molecule with many references or many admissible feature subsets cannot dominate
the reported mean. Bootstrap uncertainty also resamples molecules rather than treating
queries as independent observations.

### 6.1 Candidate validity

| Source | Cached entries | PoseBusters pass | Coordinate-identity pass | Final valid | Final valid share |
| --- | ---: | ---: | ---: | ---: | ---: |
| Qwen | 22,000 | 20,347 | 21,275 | 20,063 | 91.20% |
| LoQI | 22,000 | 19,948 | 21,479 | 19,772 | 89.87% |
| RDKit raw | 22,000 | 22,000 | 22,000 | 22,000 | 100.00% |
| RDKit minimized | 22,000 | 21,999 | 22,000 | 21,999 | 100.00% |

The learned libraries therefore reached their reported coverage despite losing roughly
9–10% of nominal slots. These rejected entries remained in the denominator.

The Qwen cache itself was completed before this allocation sampling. The immutable
original pool contained 21,947 accepted conformers. A top-up made 59 additional decoding
attempts, retained 53 additions, and rejected six identity mismatches. Sampling 1,000
cached entries must therefore not be described as making exactly 1,000 generation attempts.

## 7. Final main-text result

The final main figure has two panels: stringent shared-ligand coverage across cached
budgets, and allocation-level geometric diversity.

![Final main pharmacophore allocation figure](../jcim-overleaf/figures/figure-pharmacophore-mixture.png)

### 7.1 Headline table

| Allocation | Shared-ligand coverage at 20 | Shared-ligand coverage at 1,000 | Mean clusters at 1,000 |
| --- | ---: | ---: | ---: |
| Qwen | 49.92% | 92.70% | 279.63 |
| LoQI | 64.52% | 89.85% | 100.68 |
| Qwen/LoQI 90:10 | 57.27% | 93.40% | 273.60 |
| Qwen/LoQI 75:25 | 62.23% | 93.69% | 256.74 |
| Qwen/LoQI 50:50 | 65.45% | 93.70% | 220.46 |
| RDKit minimized | 55.75% | 68.83% | 102.42 |

The exact manuscript table is
[`tables/pharmacophore-mixture.tex`](../jcim-overleaf/tables/pharmacophore-mixture.tex).

### 7.2 Paired evidence used to calibrate the claim

| Budget | Contrast | Difference in shared-ligand coverage |
| ---: | --- | ---: |
| 20 | LoQI − Qwen | **+14.60 points [2.44, 27.65]** |
| 1,000 | Qwen − LoQI | +2.85 points [−5.06, 13.54] |
| 1,000 | 90:10 − Qwen | +0.71 points [−0.38, 2.19] |
| 1,000 | 75:25 − Qwen | +0.99 points [−0.91, 3.69] |
| 1,000 | 50:50 − Qwen | +1.00 point [−1.89, 4.94] |
| 1,000 | 50:50 − 75:25 | +0.01 point [−1.13, 1.28] |
| 1,000 | 90:10 − 75:25 | −0.29 point [−1.59, 0.59] |
| 1,000 | 50:50 − RDKit minimized | **+24.87 points [12.51, 38.72]** |

The intervals are molecule-bootstrap intervals. They are exploratory and unadjusted
for the full grid. Their purpose is not to create a binary significance narrative;
they show that the large learned-versus-RDKit difference is much better resolved than
the small differences among mixture ratios.

### 7.3 What the final result establishes

- At small budget, LoQI is more efficient than Qwen on the primary endpoint.
- At large budget, Qwen catches and numerically exceeds LoQI, while Qwen/LoQI mixtures
  produce slightly higher means.
- At budget 1,000, the 90:10, 75:25, and 50:50 shared-ligand means span only 0.30
  percentage point and are not reliably separated.
- The clearest high-budget result is the approximately 25-point gap between the
  learned mixtures and the stronger RDKit control.
- Diversity separates the mixtures more clearly: Qwen-heavy policies retain more of
  Qwen's geometric breadth.

This is an **allocation plateau**, not proof of a uniquely optimal ratio.

## 8. Full hard-task results across the four families

The main text leads with shared ligand, but the four hard tasks were not aggregated
into one score.

### 8.1 Budget 20, 6/6 features, 0.5 Å

| Recipe | Individual ligand | Shared ligand | Individual interaction | Shared protein |
| --- | ---: | ---: | ---: | ---: |
| Qwen | 39.68% | 49.92% | 28.34% | 26.33% |
| LoQI | 49.65% | 64.52% | 45.72% | 43.53% |
| Qwen/LoQI 90:10 | 44.90% | 57.27% | 35.18% | 34.07% |
| Qwen/LoQI 75:25 | 48.55% | 62.23% | 40.81% | 40.23% |
| Qwen/LoQI 50:50 | 51.08% | 65.45% | 45.25% | 44.24% |
| Qwen/LoQI 25:75 | 51.68% | 66.46% | 46.95% | 45.38% |
| RDKit raw | 36.26% | 44.19% | 24.51% | 29.32% |
| RDKit minimized | 47.51% | 55.75% | 45.47% | 44.18% |

### 8.2 Budget 1,000, 6/6 features, 0.5 Å

| Recipe | Individual ligand | Shared ligand | Individual interaction | Shared protein |
| --- | ---: | ---: | ---: | ---: |
| Qwen | 84.92% | 92.70% | 85.76% | 88.03% |
| LoQI | 79.37% | 89.85% | 79.72% | 75.82% |
| Qwen/LoQI 90:10 | 86.24% | 93.40% | 86.84% | 88.61% |
| Qwen/LoQI 75:25 | 86.57% | 93.69% | 87.37% | 88.60% |
| Qwen/LoQI 50:50 | 86.31% | 93.70% | 87.24% | 87.08% |
| Qwen/LoQI 25:75 | 85.09% | 93.08% | 86.02% | 84.15% |
| RDKit raw | 61.27% | 66.71% | 46.07% | 53.64% |
| RDKit minimized | 60.63% | 68.83% | 60.91% | 55.36% |

The highest learned mean exceeds the stronger RDKit control by 25.30 points for
individual ligand, 24.87 for shared ligand, 26.46 for individual interaction, and
33.24 for shared protein. The identity of the highest learned recipe changes across
families, reinforcing the decision not to declare one ratio universally best.

The complete four-family budget figure is retained in Supporting Information:

![All-family stringent coverage](../jcim-overleaf/figures/supporting/cdpkit-all-family-coverage.png)

The corresponding table, including effective clusters and validity accounting, is
[`tables/supporting-pharmacophore-mixture.tex`](../jcim-overleaf/tables/supporting-pharmacophore-mixture.tex).

## 9. Diversity and the final allocation interpretation

Coverage only asks whether a query is reached at least once. It does not measure how
many distinct geometries are present. Diversity was therefore kept as a separate axis.
For each allocation and budget, 20 reproducible libraries were drawn, valid conformers
were greedily clustered by symmetry-aware heavy-atom RMSD, and results were averaged
first across draws and then across all 22 molecules.

At budget 1,000 and a 0.5 Å clustering threshold:

| Recipe | Mean clusters | Relative interpretation |
| --- | ---: | --- |
| Qwen | 279.63 | Largest breadth among evaluated recipes |
| Qwen/LoQI 90:10 | 273.60 | Retains about 97.8% of Qwen's mean cluster count |
| Qwen/LoQI 75:25 | 256.74 | Intermediate Qwen-heavy breadth |
| Qwen/LoQI 50:50 | 220.46 | Balanced source representation with less breadth |
| Qwen/LoQI 25:75 | 172.75 | LoQI-heavy, substantially narrower |
| RDKit raw | 144.61 | Broader than LoQI but with lower hard-task coverage |
| RDKit minimized | 102.42 | Similar cluster count to LoQI |
| LoQI | 100.68 | Most concentrated learned source |

This result brought diversity back into the selection story without inventing a
coverage–diversity score. Equal allocation remains the simplest policy if balanced
source representation is itself desired. Qwen-heavy allocations are equally defensible,
and more attractive when geometric breadth is prioritized.

## 10. Why generation time was excluded from the paper decision

No common hardware-matched Qwen/LoQI timing experiment was run. Qwen throughput can
change with GPU memory, batch size, and parallel execution; LoQI has a different
implementation and scaling profile. Cached-conformer counts therefore cannot be
converted to reliable wall time without a controlled protocol.

The internal report evaluated one transparent scenario:

- one Qwen candidate = one relative time unit;
- one LoQI candidate = two relative time units.

Under that assumption:

| Recipe | Relative time versus 50:50 | Candidates in the same time versus 50:50 |
| --- | ---: | ---: |
| Qwen | 66.7% | 150.0% |
| Qwen/LoQI 90:10 | 73.3% | 136.4% |
| Qwen/LoQI 75:25 | 83.3% | 120.0% |
| Qwen/LoQI 50:50 | 100.0% | 100.0% |
| Qwen/LoQI 25:75 | 116.7% | 85.7% |
| LoQI | 133.3% | 75.0% |

For 1,000 candidates, this gives costs of 1,100 units for 90:10, 1,250 for 75:25,
and 1,500 for 50:50. It gives a practical edge to Qwen-heavy policies **only if the
twofold speed assumption holds on production hardware**. It is not pharmacophore
evidence and was not used in the manuscript selection.

![Internal runtime scenario](../jcim-overleaf/internal-reports/pharmacophore-allocation-study/figures/runtime-sensitivity.png)

## 11. Final manuscript language and claim boundary

The final paper uses the following logic:

1. Qwen and LoQI are complementary sources.
2. Learned sources are substantially stronger than RDKit on the hard pharmacophore
   tasks at large scale.
3. A fixed Qwen/LoQI mixture is reasonable.
4. The data do not reliably distinguish 90:10, 75:25, and 50:50 at the intended
   high budget.
5. A 50:50 policy is easy to explain and gives equal source representation, but is
   not the diversity maximum and is not a confirmed optimum.
6. Qwen-heavy policies preserve more breadth and would receive a further operational
   advantage if Qwen is confirmed to be faster under controlled production conditions.

The paper does not claim docking enrichment, binding affinity improvement, better
downstream learning, thermodynamic populations, or independent generalization to all
chemical space.

## 12. Where the final experiment appears in the paper

| Component | File |
| --- | --- |
| Abstract summary | [`acs-template.tex`](../jcim-overleaf/acs-template.tex) |
| Motivation and closing question | [`introduction.tex`](../jcim-overleaf/introduction.tex) |
| Concise design | [`methods.tex`](../jcim-overleaf/methods.tex) |
| Main result | [`results.tex`](../jcim-overleaf/results.tex) |
| Allocation interpretation and limits | [`discussion.tex`](../jcim-overleaf/discussion.tex) |
| Final outcome | [`conclusions.tex`](../jcim-overleaf/conclusions.tex) |
| Detailed protocol | [`evaluation-protocol-appendix.tex`](../jcim-overleaf/evaluation-protocol-appendix.tex) |
| Supporting study | [`cdpkit-pharmacophore-appendix.tex`](../jcim-overleaf/cdpkit-pharmacophore-appendix.tex) |
| Main figure definition | [`figures.tex`](../jcim-overleaf/figures.tex) |
| Main table | [`tables/pharmacophore-mixture.tex`](../jcim-overleaf/tables/pharmacophore-mixture.tex) |
| Supporting tables | [`tables/supporting-pharmacophore-mixture.tex`](../jcim-overleaf/tables/supporting-pharmacophore-mixture.tex) |

---

# Part II. Completed analyses not retained in the final paper

## 13. Original 4/4 reference-cell analysis and breadth-versus-density result

The completed four-family run initially emphasized 4/4 features at 0.5 Å. At budget
1,000 this setting was close to saturation:

| Family | Qwen coverage | LoQI coverage | Qwen valid-hit share | LoQI valid-hit share |
| --- | ---: | ---: | ---: | ---: |
| Individual ligand | 98.33% | 94.39% | 31.99% | 40.26% |
| Shared ligand | 99.78% | 95.74% | 39.84% | 47.51% |
| Individual interaction | 98.79% | 94.77% | 28.49% | 36.89% |
| Shared protein | 99.40% | 93.10% | 27.55% | 31.21% |

This revealed a useful generator distinction:

- **Qwen breadth:** it reaches more different hypotheses.
- **LoQI density:** among hypotheses it reaches, a larger fraction of its candidates
  are matching conformers.

The result was scientifically useful, but the nearly saturated coverage values were
not ideal as the paper's final discriminator. The manuscript therefore led with the
harder frozen 6/6, 0.5 Å cell. The 4/4 analysis remains in the complete run report and
tables but is not a main-paper endpoint.

## 14. Full-grid generator separation

Across the 336 primary Qwen-versus-comparator cells
(`4 families × 7 feature rules × 3 radii × 4 budgets`):

| Comparator | Cells | Qwen numerically higher | Equal | Comparator higher | Interval favors Qwen | Interval includes zero | Interval favors comparator |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| LoQI | 336 | 279 | 6 | 51 | 83 | 241 | 12 |
| RDKit raw | 336 | 302 | 26 | 8 | 210 | 126 | 0 |
| RDKit minimized | 336 | 260 | 35 | 41 | 112 | 219 | 5 |

This analysis supports a strong learned-versus-RDKit distinction, particularly against
raw RDKit, but not a clean universal Qwen-versus-LoQI ranking. It also explains why a
small number of headline cells should not be interpreted as independent confirmatory
tests.

The complete generator-separation grid is archived as
[`generator-separation-grid.pdf`](../jcim-overleaf/results-data/cdpkit-pharmacophore-mixture/generator-separation-grid.pdf).

An additional descriptive view averages the complete requirement/radius grid within
each family, recipe, and budget. It is useful as a saturation check but is not used to
select an allocation:

![Full-grid descriptive sensitivity](../jcim-overleaf/internal-reports/pharmacophore-allocation-study/figures/full-grid-mean-coverage.png)

## 15. Molecule-wise mixture complementarity check

An additional analysis compared each mixture with the **better pure Qwen or LoQI
probability separately for each molecule**. This is stricter than comparing a mixture
with the panel-wide stronger pure mean.

At budget 1,000, every tested mixture had a small negative mean difference from that
molecule-wise better-pure oracle in every family. Across all four budgets at 4/4 and
0.5 Å, none of the 48 family/mixture cells had a positive mean gain; values ranged from
−3.59 to −0.01 percentage points.

This does not mean mixtures are useless. A fixed global policy cannot know the better
source for each new molecule, and mixtures improved several panel-wide small-budget
means. It does mean that the experiment did not demonstrate universal molecule-level
complementarity. That result was one reason to avoid describing 50:50 as proven best.

## 16. Shared-query construction sensitivities

The paper's primary shared queries used two construction poses with support required
in both. Additional three-pose constructions were completed:

| Family | Construction/support | Eligible molecules | Qwen | LoQI | 90:10 | 75:25 | 50:50 | Stronger RDKit |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Shared ligand | 3 poses / all | 17 | 93.40% | 90.07% | 93.36% | 93.35% | 93.43% | 65.26% raw |
| Shared ligand | 3 poses / at least 2 of 3 | 17 | 92.03% | 89.93% | 92.51% | 92.79% | 92.78% | 61.83% raw |
| Shared protein | 3 poses / at least 2 of 3 | 9 | 78.15% | 78.52% | 80.50% | 82.55% | 83.63% | 52.04% minimized |
| Shared protein | 3 poses / all | 6 | 78.89% | 74.00% | 81.01% | 82.92% | 83.99% | 48.33% raw |

These variants preserved the learned-versus-RDKit separation. The shared-protein
variants had only 6–9 eligible molecules, so the ratio ordering was considered too
unstable for a production recommendation.

## 17. Native-compatibility and common-cohort checks

Two denominator controls were completed:

- restrict to hypotheses compatible with at least one selected or held-out native pose;
- restrict all four families to molecules shared across all four query families.

The Qwen-heavy profile and learned-versus-RDKit separation survived both controls.
These checks ruled out the simplest explanation that the headline ordering was caused
only by changing family eligibility or native-incompatible shared hypotheses. They are
available in the complete benchmark outputs but were not needed in the paper narrative.

## 18. ATC48 replication of the four-family CDPKit protocol

A separate 48-ligand extension ran the same four-family protocol. It is distinct from
the older Pharmit ATC48 extension described later.

ATC48 lacks PLINDER pocket-cluster labels, so shared folds used exact ligand identity
plus exact UniProt target. Construction and held-out evaluation PDB structures remained
disjoint. The completed run contains 65,589 queries across 48 ligands and 379 reference
complexes. All 48 screening shards and all 48 diversity shards completed.

### 18.1 ATC48 query scope

| Family | Queries | Ligands | Parent hypotheses |
| --- | ---: | ---: | ---: |
| Individual ligand | 22,392 | 48 | 278 |
| Shared ligand | 17,373 | 28 | 227 |
| Individual interaction | 16,971 | 46 | 257 |
| Shared protein | 8,853 | 26 | 168 |

### 18.2 ATC48 4/4 endpoint at budget 1,000 and 0.5 Å

| Recipe | Individual ligand | Shared ligand | Individual interaction | Shared protein |
| --- | ---: | ---: | ---: | ---: |
| Qwen | 97.80% | 98.40% | 97.84% | 99.13% |
| LoQI | 93.59% | 97.41% | 94.77% | 98.55% |
| Qwen/LoQI 90:10 | 97.97% | 98.57% | 98.12% | 99.25% |
| Qwen/LoQI 75:25 | 97.98% | 98.62% | 98.21% | 99.30% |
| Qwen/LoQI 50:50 | 97.79% | 98.52% | 98.08% | 99.20% |
| Qwen/LoQI 25:75 | 97.25% | 98.24% | 97.63% | 98.95% |
| RDKit raw | 91.42% | 93.95% | 92.83% | 95.00% |
| RDKit minimized | 92.21% | 96.79% | 94.46% | 97.54% |

### 18.3 Harder ATC48 ligand-only cells

| Recipe | Individual 5/5 | Individual 6/6 | Shared 5/5 | Shared 6/6 |
| --- | ---: | ---: | ---: | ---: |
| Qwen | 87.68% | 78.88% | 89.20% | 80.69% |
| LoQI | 82.35% | 71.63% | 89.33% | 80.69% |
| Qwen/LoQI 90:10 | 88.82% | 80.10% | 90.15% | 81.40% |
| Qwen/LoQI 75:25 | 89.32% | 80.48% | 90.71% | 81.77% |
| Qwen/LoQI 50:50 | 89.22% | 80.33% | 90.97% | 82.05% |
| Qwen/LoQI 25:75 | 88.31% | 79.42% | 90.90% | 82.23% |
| RDKit raw | 68.32% | 53.10% | 72.27% | 58.81% |
| RDKit minimized | 75.68% | 64.80% | 85.60% | 74.03% |

### 18.4 ATC48 diversity

| Recipe | Mean clusters at 1,000 | Effective clusters | Valid yield |
| --- | ---: | ---: | ---: |
| Qwen | 286.0 | 229.4 | 88.7% |
| LoQI | 102.6 | 63.5 | 91.0% |
| Qwen/LoQI 90:10 | 280.0 | 218.3 | 88.9% |
| Qwen/LoQI 75:25 | 262.7 | 187.1 | 89.3% |
| Qwen/LoQI 50:50 | 224.1 | 134.6 | 89.9% |
| Qwen/LoQI 25:75 | 174.4 | 93.6 | 90.4% |
| RDKit raw | 223.8 | 182.3 | 99.9% |
| RDKit minimized | 165.6 | 130.0 | 99.9% |

The ATC48 result is consistent with the PLINDER conclusion: Qwen-heavy allocations
retain more diversity; the coverage differences among the Qwen-heavy mixtures are
small; and harder cells show a substantial learned-versus-RDKit separation. It did
not resolve a unique allocation ratio.

It was left out of the final manuscript to keep one coherent closing experiment,
avoid turning the ending into a sequence of exploratory extensions, and keep the
selection anchored to the PLINDER multiple-pose panel already central to the paper.
The omission is a presentation decision, not a failed run.

The native result directory is
`data/results/cdpkit_atc48_exploration_v1/` in the benchmark analysis workspace.
Its coverage and diversity source hashes are:

- coverage: `06fd60503494ce250b29688436b7355ba81552d173d10e8719106c8e5899d4e5`
- diversity: `438c27e6ee17e928f61c1682a5c4949e4debb8bac400259504ae9370608d9f20`

## 19. Earlier protein-contact pharmacophore experiment

Before the four-family CDPKit design, a different experiment used positional queries
made only from direct protein-contact ligand features. Pharmit supplied pinned feature
definitions, while final membership exhaustively enumerated injective type-compatible
correspondences and required a proper rigid Kabsch fit. These queries were useful for
binding-site relevance but did not provide a ligand-only allocation endpoint.

### 19.1 PLINDER-22 protein-contact pilot

- 1,067 retained reference complexes;
- 932 eligible queries from 22 molecules;
- primary positional radius 0.5 Å;
- cached budget 1,000;
- broad method panel plus a 50:50 Qwen/LoQI mixture.

| Library | Coverage | Molecule-bootstrap interval |
| --- | ---: | ---: |
| Qwen/LoQI 50:50 | 78.12% | [65.29%, 90.01%] |
| LoQI | 73.63% | [58.86%, 86.50%] |
| Qwen 1.7B FSQ | 71.22% | [56.74%, 85.04%] |
| Torsional Diffusion | 70.58% | [55.24%, 84.96%] |
| MCF | 69.93% | [55.40%, 83.68%] |
| FlowR | 69.08% | [54.92%, 82.66%] |
| NExT-Mol | 67.13% | [51.47%, 81.64%] |
| RDKit minimized | 52.93% | [38.41%, 67.06%] |
| RDKit raw | 52.11% | [35.77%, 68.40%] |

The mixture-minus-Qwen difference was +6.90 percentage points with an interval of
[+0.26, +15.44]. This initially appeared to support an equal mixture.

### 19.2 Protein-contact ATC48 extension

The generator-blind extension selected 48 ligand identities and 379 complexes. Of
these, 311 queries from 44 molecules were eligible.

| Library | Coverage | Molecule-bootstrap interval |
| --- | ---: | ---: |
| Qwen/LoQI 50:50 | 71.69% | [59.91%, 82.89%] |
| Qwen 1.7B FSQ | 70.31% | [58.06%, 81.47%] |
| LoQI | 68.30% | [56.08%, 80.11%] |
| RDKit minimized | 57.29% | [45.53%, 68.52%] |
| RDKit raw | 46.66% | [34.54%, 58.82%] |

The mixture-minus-Qwen difference shrank to +1.38 points with an interval of
[−1.79, +5.50]. The larger extension therefore did not confirm the pilot's mixture
advantage. An exact-identity audit found Qwen training records for 17 of the 44
eligible identities, and absence of an exact match did not exclude scaffold or
near-neighbor overlap.

The experiment also showed that pharmacophore and whole-molecule RMSD hits were not
interchangeable. Candidate-query pairs existed in both “pharmacophore only” and “RMSD
only” categories.

![Superseded protein-contact result](../jcim-overleaf/figures/supporting/pharmacophore-query-coverage.png)

This study was removed because the final paper did not need two pharmacophore
experiments. Its primary query family was protein informed, its apparent equal-mixture
advantage weakened in the extension, and it did not directly answer the final
protein-agnostic allocation question. The evidence remains archived under
[`results-data/pharmacophore-query/`](../jcim-overleaf/results-data/pharmacophore-query/README.md).

## 20. Seven-recipe protein-contact dataset experiment

A related dataset-construction experiment combined the frozen protein-contact queries
with diversity measurements and fixed Qwen/LoQI allocations. It compared Qwen, LoQI,
75:25, 50:50, 25:75, and the two RDKit controls at budgets 100, 500, and 1,000.
PoseBusters failures consumed budget. Diversity used 20 actual mixed-library draws,
not a weighted average of pure-source diversity.

### 20.1 PLINDER-22 endpoint

| Recipe | Protein-contact coverage at 0.5 Å | Mean clusters at 0.5 Å |
| --- | ---: | ---: |
| Qwen | 71.0% | 289.4 |
| LoQI | 73.0% | 105.9 |
| Qwen/LoQI 75:25 | 77.8% | 266.0 |
| Qwen/LoQI 50:50 | 77.6% | 228.4 |
| Qwen/LoQI 25:75 | 76.6% | 179.0 |
| RDKit raw | 52.1% | 144.7 |
| RDKit minimized | 52.9% | 102.4 |

The 75:25–50:50 coverage difference was only +0.21 point with interval
[−1.04, +1.61]. Relative to Qwen, 75:25 gained 6.82 coverage points but lost 23.4
clusters. Relative to LoQI, it gained 4.85 points and 160.1 clusters.

### 20.2 ATC48 endpoint

| Recipe | Protein-contact coverage at 0.5 Å | Mean clusters at 0.5 Å |
| --- | ---: | ---: |
| Qwen | 70.3% | 307.7 |
| LoQI | 68.3% | 121.7 |
| Qwen/LoQI 75:25 | 71.9% | 285.2 |
| Qwen/LoQI 50:50 | 71.7% | 245.1 |
| Qwen/LoQI 25:75 | 71.2% | 194.5 |
| RDKit raw | 46.7% | 234.8 |
| RDKit minimized | 57.3% | 173.9 |

The 75:25–50:50 difference was +0.23 point with interval [−0.90, +1.27]. Again,
coverage did not resolve the two mixtures, while diversity clearly favored the
Qwen-heavy ratio.

This experiment was an important precursor. It established that mixture ratios could
be nearly tied on coverage yet materially different in diversity. It was not retained
as the final paper experiment because it still relied only on protein-contact queries
and did not solve the protein-agnostic-selection framing problem.

## 21. Initial 18-recipe/FlowR exploration

The earliest dataset-recipe protocol contained 18 recipes and included FlowR. During
execution, the FlowR benchmark adapter was found to add force-field relaxation, mirror
correction, and stereochemistry rejection/refill. Those operations could not be treated
as an unchanged published FlowR conformer-generation protocol. FlowR generation and
dependent jobs were therefore cancelled, while the frozen protocol and partial artifacts
were preserved.

The active experiment was narrowed to seven recipes: Qwen, LoQI, three mixtures, and
two RDKit controls. Because the scope revision followed inspection of preliminary
results, it was explicitly treated as exploratory rather than preregistered validation.
No result from the cancelled 18-recipe arm was used to choose the paper allocation.

## 22. Analyses deliberately not run or not treated as evidence

### 22.1 Dense ratio tuning

Ratios such as 60:40 or a continuous optimization of Qwen fraction were deliberately
not pursued. Once 75:25 was added, selecting additional custom ratios would raise an
open-ended question about why neighboring ratios were omitted. The final design instead
used a small set of interpretable fixed allocations and showed that the large-budget
surface was flat across 90:10, 75:25, and 50:50.

### 22.2 Hardware-matched generation timing

The Qwen-versus-LoQI speed comparison was not executed under common hardware,
batching, concurrency, and completion criteria. The internal 1:2 calculation is a
scenario analysis only.

### 22.3 Cross-ligand PPAR-γ arm

The four-family PLINDER report records an optional cross-ligand PPAR-γ arm that was
not run. It contributes no evidence.

### 22.4 Downstream validation

No model was retrained on a selected mixed conformer dataset. No docking, virtual
screening, affinity, or pharmacophore-conditioned generation experiment was performed.
The present evidence concerns structural coverage and diversity of cached libraries.

### 22.5 Rotatable-bond-dependent conformer budgets

The discussion later motivated a separate question: rigid ligands should not
automatically receive 1,000 conformers, so can a simple budget rule be estimated from
existing CASF ref data rather than choosing arbitrary rotatable-bond bins? That work is
conceptually downstream of the allocation study. It is not part of the pharmacophore
evidence summarized here and should be documented separately once its analysis and
manuscript status are finalized.

---

# Part III. Code, evidence, and reproduction

## 23. Paper-repository evidence package

The compact, versioned evidence for the final experiment is
[`jcim-overleaf/results-data/cdpkit-pharmacophore-mixture/`](../jcim-overleaf/results-data/cdpkit-pharmacophore-mixture/README.md).

Important files:

| File | Purpose |
| --- | --- |
| [`coverage-primary.csv`](../jcim-overleaf/results-data/cdpkit-pharmacophore-mixture/coverage-primary.csv) | Complete 2,688-cell primary coverage grid |
| [`paired-ligand-only.csv`](../jcim-overleaf/results-data/cdpkit-pharmacophore-mixture/paired-ligand-only.csv) | Molecule-paired ligand-only contrasts |
| [`diversity-summary.csv`](../jcim-overleaf/results-data/cdpkit-pharmacophore-mixture/diversity-summary.csv) | Greedy/effective diversity across recipes and budgets |
| [`query-scope.csv`](../jcim-overleaf/results-data/cdpkit-pharmacophore-mixture/query-scope.csv) | Query and parent counts by family |
| [`validity-method-counts.csv`](../jcim-overleaf/results-data/cdpkit-pharmacophore-mixture/validity-method-counts.csv) | Validity-gate accounting |
| [`protocol.json`](../jcim-overleaf/results-data/cdpkit-pharmacophore-mixture/protocol.json) | Frozen protocol |
| [`provenance.json`](../jcim-overleaf/results-data/cdpkit-pharmacophore-mixture/provenance.json) | Source paths and SHA-256 hashes |
| [`run-status.json`](../jcim-overleaf/results-data/cdpkit-pharmacophore-mixture/run-status.json) | Completion and implementation hashes |
| [`archive.py`](../jcim-overleaf/results-data/cdpkit-pharmacophore-mixture/archive.py) | Rebuild compact archive from full analysis outputs |
| [`render.py`](../jcim-overleaf/results-data/cdpkit-pharmacophore-mixture/render.py) | Render manuscript tables and figures |
| [`verify.py`](../jcim-overleaf/results-data/cdpkit-pharmacophore-mixture/verify.py) | Validate counts, numerical claims, and file hashes |

The complete coverage source hash is
`119939f8e8dca2048c7a6c6c28b89a68778a1f85cb607ec88fb80bb1265966ce`.
The complete diversity source hash is
`74d3f7aa82e66c14178627bc1cdb6bdb6064042741a64b8d4dd4d75d18433801`.

The final run recorded these implementation hashes:

- analysis implementation: `6e182bc9049a250d4c3f799dcb275ee123cf78d8ae93820f2ef4fa0a028f5665`
- command-line implementation: `889c1b9e323653c00cb54a0631a9757e5911602af36fb3ac023ad6f45a8ae2fd`

## 24. Analysis code inventory

The full computations were run in the separate benchmark repository. Relevant paths
in that workspace are:

```text
src/casf_benchmark/analysis/plinder22_cdpkit.py
src/casf_benchmark/cli/cdpkit_plinder22_exploration.py
src/casf_benchmark/cli/cdpkit_atc48_exploration.py
src/casf_benchmark/config/pharmacophore_exploration_plinder22.yaml
src/casf_benchmark/config/pharmacophore_exploration_atc48.yaml
tests/test_plinder22_cdpkit.py
scripts/run_cdpkit_atc48_range_recovery.sbatch
scripts/run_cdpkit_atc48_source_recovery.sbatch
```

The older protein-contact and dataset-recipe implementations are available on the
[`codex/pharmacophore-query-experiment`](https://github.com/YerevaNN/casf-benchmark/tree/codex/pharmacophore-query-experiment)
branch:

```text
src/casf_benchmark/analysis/pharmacophore.py
src/casf_benchmark/analysis/dataset_recipes.py
src/casf_benchmark/cli/analyze_pharmacophores.py
src/casf_benchmark/cli/analyze_dataset_recipes.py
src/casf_benchmark/config/pharmacophore_plinder22.yaml
src/casf_benchmark/config/pharmacophore_plinder_atc48.yaml
src/casf_benchmark/config/dataset_recipe_experiment.yaml
scripts/topup_pharmacophore_qwen.py
scripts/build_pharmacophore_atc48.py
scripts/generate_pharmacophore_baselines.py
scripts/audit_pharmacophore_training_overlap.py
tests/test_pharmacophore.py
tests/test_dataset_recipes.py
```

The exact CDPKit execution code and large native result directories were not copied
into the paper repository. The paper archive instead preserves hashes of the executed
implementation, frozen inputs, compact outputs, and rendered artifacts.

## 25. Reproduction commands for the paper assets

From the paper repository root:

```bash
python jcim-overleaf/results-data/cdpkit-pharmacophore-mixture/archive.py
python jcim-overleaf/results-data/cdpkit-pharmacophore-mixture/render.py
python jcim-overleaf/results-data/cdpkit-pharmacophore-mixture/verify.py
python jcim-overleaf/appendix-data/verify.py
```

The archive step requires access to the full benchmark result directory recorded in
`provenance.json`. The renderer and verifier operate on the compact versioned evidence.

The more inclusive internal report and its figures can be rebuilt with:

```bash
python jcim-overleaf/internal-reports/pharmacophore-allocation-study/build_report.py
```

Its source is
[`internal-reports/pharmacophore-allocation-study/report.md`](../jcim-overleaf/internal-reports/pharmacophore-allocation-study/report.md).

## 26. Reproduction commands for the full PLINDER four-family run

From an appropriately configured checkout of the benchmark repository:

```bash
source .venv/bin/activate
python -m casf_benchmark.cli.cdpkit_plinder22_exploration inventory
python -m casf_benchmark.cli.cdpkit_plinder22_exploration references
python -m casf_benchmark.cli.cdpkit_plinder22_exploration queries
python -m casf_benchmark.cli.cdpkit_plinder22_exploration databases
python -m casf_benchmark.cli.cdpkit_plinder22_exploration validate
python -m casf_benchmark.cli.cdpkit_plinder22_exploration screens
python -m casf_benchmark.cli.cdpkit_plinder22_exploration diversities
python -m casf_benchmark.cli.cdpkit_plinder22_exploration summarize
```

These stages are resumable and validate existing artifact hashes before reuse. The
full run recorded one CDPKit process failure mode for Cyclothiazide; its matrix was
reconstructed from gap-free, hash-checked source/query ranges and passed the same
frozen-input and axis checks. No partial result was accepted.

## 27. Validation state

At the time this documentation was prepared:

- the final compact archive verified 2,688 primary coverage cells;
- 224 stringent ligand-only paired contrasts verified;
- all archived input and rendered output hashes matched;
- the Supporting Information expanded to 12 tables and 12 figures with all labels
  and artwork present;
- the superseded protein-contact archive also passed its independent verifier;
- the PLINDER four-family run reported 22/22 completed screening shards, 22/22
  completed diversity shards, and zero failed shards;
- the ATC48 four-family run reported 48/48 completed screening shards, 48/48
  completed diversity shards, and zero failed shards.

## 28. Short final interpretation

The complete body of work supports a restrained but useful production conclusion.
Learned Qwen/LoQI libraries recover substantially more difficult pharmacophore feature
arrangements than the RDKit controls at large cached budgets. Qwen supplies greater
geometric breadth; LoQI supplies stronger small-budget coverage and denser matching
populations. Mixing them is reasonable, but the evaluated high-budget ratios lie on a
coverage plateau. Equal allocation is a simple balanced policy, while Qwen-heavy
allocations preserve more diversity and may be faster if the unverified throughput
assumption holds. No experiment in this record establishes a uniquely optimal ratio.

