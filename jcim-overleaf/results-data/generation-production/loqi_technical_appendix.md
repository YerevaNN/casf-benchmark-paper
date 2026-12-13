# LoQI technical appendix

[Back to the LoQI summary and results](../loqi_generation_reproducibility_report.md).
This appendix preserves the complete technical report, including settings,
evidence, failures and limitations.
See also the [figure/evidence guide and runtime source capsule](README.md).

Report date: 3 December 2026. Historical execution timestamps are UTC.

**The custom Triton and CUDA Graph implementation won the measured throughput
comparison.** The last million-attempt allocation took **9 min 32 s on four B200s**,
versus **24 min 42 s** for the other campaign's compiled BF16 implementation and
**67 min 25 s** for the earlier compiled, factored strict-FP32 implementation.
The corresponding allocation-time speedups were **2.591×** and **7.072×**.

The subsequent population run completed the full supplied **1,763,929-structure
index**, at **one tenth of each Qwen attempt budget**: **127,221,015 successful
generation records**, zero recorded generation failures, **7,069 sealed shards**,
and **83,260,180,995 payload bytes**. It used **89.967778 allocated B200 GPU-hours**
across **465 one-GPU tasks**, with four GPUs at peak. The two production parts
spanned **23 h 54 min 58 s**, from the first allocation to the last.

There are three important distinctions:

- The 67-minute strict-FP32 handoff was superseded; it is not the final winner.
- The Triton million run completed its data but failed its original legacy diversity
  gate. A later, separate full-cohort reassessment passed. Its original Slurm failure
  was not erased or relabeled as a successful allocation.
- The population used the Triton mixed-precision path for smaller molecules and a
  separate strict-IEEE-FP32 implementation for the 4,760 largest molecules. Generation
  success and file integrity do not establish physical or stereochemical correctness.

A machine-readable [observation snapshot](../loqi_generation_evidence/observed_statistics_20261203.json)
preserves the source receipt hashes, engine hashes, accounting query and numerical
totals. It combines read-only native metadata/file-size inspection with existing
audits; it is not a new reread of every coordinate payload.

## 1 The two optimization campaigns

The campaigns share a checkpoint and 25-step raw diffusion objective, but differ
substantially in their execution implementation.

| Property | Compiled PyTorch campaign | Custom Triton campaign |
| --- | --- | --- |
| Main engine | Optimized LoQI graph operations and `torch.compile` | Custom fused kernels and CUDA Graph replay |
| Final optimized arithmetic | BF16 with selected FP32 operations | FP16 tensor-core multiplication, FP32 accumulation and selected TF32 operations |
| Cross-ligand packing | Equal-atom-count ligands packed together | Adapter admits one ligand identity per call |
| Output overlap | Bounded asynchronous writing | Population launcher generates and seals sequential shard batches |
| Million-attempt allocation | Job 11118, 1,482 s | Job 10631, 572 s |
| Million allocation cost | 1.646667 B200 GPU-hours | 0.635556 B200 GPU-hours |
| Population selection | Not the final population engine | Selected, with a strict-FP32 large-molecule complement |

The compiled campaign also produced the earlier strict-FP32 reference. Its initial
handoff, dated 30 November, selected static compilation plus combined message
projection factoring. Later work qualified BF16 and packing under a broader,
valid-only quality protocol. Thus an early statement that BF16 candidates failed
does not describe every later BF16 experiment.

Neither campaign reduced the 25 diffusion steps, retrained the checkpoint, applied
AIMNet minimization, selected low-energy outputs, or pruned conformers after generation.
The Triton arithmetic change is material: retaining the same checkpoint file does
not mean every intermediate multiplication is strict FP32 or every output is bitwise
identical to the upstream implementation.

The two million runs also used different request compositions. The compiled runner
used ten 100-attempt passes; the Triton benchmark admitted up to 1,000 attempts for
one ligand together, subject to capacity limits. Their allocation comparison is
real, but is not an isolated kernel ablation at identical batch composition.

Sources: the archived `loqi-production100-campaign-v1/FINAL_REPORT.json`,
`loqi-million-production100-v1/BENCHMARK_REPORT.json`, the original optimization
execution ledger, and `loqi-megakernel-10631-quality-reassessment-v1/FINAL_REPORT.json`.
These directories are beneath:

```text
/mnt/weka/mbedrosian/firebird-artifacts/casf-chembl34/experiments
```

## 2 Vanilla LoQI and the model identity

The vanilla control used the upstream LoQI diffusion sampler in eager PyTorch,
ordinary upstream dispatch/self-conditioning, the original graph-processing and
scatter-based operations, and FP32 arithmetic. It generated coordinates directly
from the supplied molecular graph; unlike Qwen, it did not autoregressively
regenerate a graph-and-coordinate-token stream and had no FSQ decoding stage.

Its configuration used 25 steps, explicit hydrogen addition, stereo bonds,
isolated-ligand sampling, no postprocessing and no post-generation minimization.
The early upstream control specified reference batch size 1,024, reference atom
count 50, maximum batch 1,024, and the capacity rule:

```text
effective batch = max(1, min(max_batch, floor(reference_batch × (reference_atoms/N)^2)))
```

Here `N` includes hydrogens. LoQI's complete graph has `N × (N−1)` directed edges,
so atom count affects memory and work approximately quadratically. A batch size
that is comfortable for a small molecule is not safe for a large macrocycle.

The original measured throughput reference was **200,000 attempts in 36 min 26 s**
on four B200s. Scaling that rate gives 182 min 10 s per million, but that is an
**extrapolation**, not a measured vanilla million run. A separate completed compiled
million reference, job 10513, took **82 min 50 s**.

The shared model has **18,146,497 active parameters including self-conditioning**,
or 72,585,988 FP32 parameter bytes. Its checkpoint is 363,786,822 bytes because
the checkpoint is larger than the active parameter tensor payload alone.

```text
Native artifact directory:
  /mnt/fs2/casf-chembl34/releases/firebird_b200_v6/artifacts/chembl34_inference_v1/loqi

loqi.ckpt SHA256:
  5ebf59836216a4249f5d856c6f3c750d86f9651acfb8745640f13ffaaeb0c007
config.yaml SHA256:
  f0520209997ddbe94ad9d839d1c77ce15b07f5aea6c66722eef8d9bd1f49db16
node_distribution.pickle SHA256:
  3ad948408cfedf293f0001caef3b8c3b2391e3ec44313a9c60a6d59d3e91c04e
```

The author-derived graph adapter identifies upstream LoQI revision
`3f1c3fe015ca07b0d7f907d8f6ebc4b5dea7ba83`. The campaign wrapper/reference reader
was pinned at `2b4861c38c1a364fcd9045f2ca44e0d4c3bfa84d`; the custom kernels were
additional external files, not code contained in that Git revision.

Sources: the upstream-control YAML and
`loqi-throughput-optimization-v1/LOQI_MODEL_RESULTS_QUALITY_HANDOFF.md` in the
`casf-chembl34` artifact directory, plus the recorded benchmark artifact identities.

## 3 Optimization history and measured timings

### Compiled PyTorch improvements

The first campaign tested capacity and process counts, mixed-ligand packing,
coordinate-only sampling with invariant-graph reuse, direct EMA dispatch, batched
attention, reshape-based homogeneous graph reductions, fused coordinate projections,
time-conditioning caches, static/dynamic compilation, CUDA Graphs, autotuning and
specialization limits. It also explored multiple precision configurations.

Useful structural changes included replacing scatter work on homogeneous complete
graphs with ordered reshape/reduction operations, caching invariant graph inputs,
and factoring projections into invariant/node components rather than repeatedly
projecting concatenated edge features. Static compilation with specialization limit
64 and combined FP32 factoring won the early campaign. Extra resident processes,
several dynamic/dense layouts and early BF16 variants were not automatically promoted.

The early winner, job 10533, used one process per GPU, four independent workers,
94 whole atom-count shape groups and five 200-attempt requests per ligand. It retained
strict FP32/no TF32, 25 steps and upstream self-conditioning. Its 1,000 ×1,000
workload passed exact accounting and an original-upstream 100-ligand/prefix-200
quality comparison. The output was not bitwise-equivalent to every upstream draw.

Later compiled BF16 work combined full-model BF16, equal-size cross-ligand packing,
cache reuse and bounded asynchronous storage. Its selected 100-attempt warm pass
took **114.780 s for 100,000 attempts** on four B200s, about 871.23 attempts/s across
the node. That warm result is not a cold million timing. The subsequent actual
million allocation, job 11118, took 1,482 s; generation plus sealed storage took
**1,365.072 s**. The warm final 900,000 attempts took **1,030.517 s**.

The compiled campaign's own report charged **6.854444 tuning B200 GPU-hours** for
its recorded production100 tuning scope. That figure does not include all earlier
FP32 experiments, the separate Triton campaign, or population generation, and must
not be presented as the total research compute cost.

### Custom Triton improvements

The second campaign rewrote the main GPU path rather than only compiling the
existing Python dynamics. Its source/notes identify the following changes:

1. Factor linear projections across complete-graph mean reductions and move
   suitable source/target projections from edge level to node level. This avoids
   materializing some large edge-message tensors while preserving the algebraic
   expression, although floating-point operation order changes.
2. Fuse edge MLPs, normalization, attention, activation/clamp, coordinate updates
   and graph reductions into specialized Triton kernels, reducing intermediate
   global-memory traffic and launch overhead.
3. Use FP16 tensor-core inputs with FP32 accumulation on the small-molecule path,
   persistent/prepacked weights, and specialized multi-node reductions.
4. Precompute per-step conditioning and replay a captured ten-layer dynamics graph
   through the full 25-step diffusion process. Reuse static workspaces rather than
   allocating graph intermediates at every step.
5. Avoid unnecessary shape-specialized Triton recompilation by marking dynamic
   shape integers appropriately and using common block-size choices.
6. Load checkpoint state directly into the custom engine instead of constructing
   the full upstream Lightning/PyG model stack; construct equivalent input graph
   features with RDKit/PyTorch operations.
7. Preserve baseline 200-attempt RNG subwindows inside a larger generation batch,
   since merely using the same per-attempt seeds does not preserve a batched RNG
   stream when batch construction changes.

The final population adapter still rejected mixed ligand identities in one call.
The compiled campaign's cross-ligand packing and asynchronous output ideas were
therefore **not demonstrated as a combined hybrid with the winning Triton engine**.
They remain plausible complementary work, not part of the delivered measurements.

### Timing table and scope

| Stage | Attempts | Four-B200 time | Allocated GPU-hours | Interpretation |
| --- | ---: | ---: | ---: | --- |
| Original measured upstream rate | 200,000 | 36m26s | About 2.429 | Different attempt count; not a million measurement |
| Earlier compiled million, 10513 | 1,000,000 | 82m50s | 5.522222 | Completed historical reference |
| Factored strict-FP32 million, 10533 | 1,000,000 | 67m25s | 4.494444 | Early campaign winner |
| Compiled BF16 and packed runner, 11118 | 1,000,000 | 24m42s | 1.646667 | Later first-campaign result |
| Triton million, 10631 | 1,000,000 | 9m32s | 0.635556 | Allocation ended FAILED at legacy quality gate; saved outputs complete |

Job 10631's worker makespan was **443.338962 s**, or 7m23.34s, while Slurm allocated
**572 s**. Its reported generation-only maximum was about **364.573 s**. Initialization,
storage and launcher/audit work have different boundaries. In particular, quoting
443 s against the other campaign's 1,482 s allocation overstates the matched-scope
speedup. The allocation comparison is 1,482/572 = **2.590909×**.

Earlier megakernel notes projected approximately 380–395 seconds and a 10×-plus
gain against 4,045 seconds. Those projections are not the final measured allocation.
The final matched allocation gain against that strict-FP32 reference was
4,045/572 = **7.071678×**. The recorded million contains one million successful,
finite-coordinate outputs and one million byte-distinct coordinate hashes; byte
distinctness is not geometric uniqueness after alignment.

Sources: `BENCHMARK_REPORT.json` for each completed campaign, the Triton
`NOTES_AND_HANDOFF.md` on Firebird, and the preserved job-10631 integrity report.

## 4 Quality gates and why the original failure remains relevant

The original job-10631 legacy comparison checked the first 200 attempts on a
100-ligand panel. It recorded mean sampled pairwise RMSD **1.909377 Å** versus
**2.022533 Å** for its reference, below the required 95% ratio. The job ended
Slurm `FAILED`, exit `2:0`, even though all million conformers had been written.
The output-integrity audit passed; the original quality gate failed. Both facts
remain part of the provenance.

A separate saved-output reassessment compared the entire 1,000-ligand ×1,000
cohort with the strict-FP32 job-10533 reference. It generated no new conformers,
modified no coordinates and excluded no molecules. It compared geometry yield
and **valid-only**, equal-size diversity samples, using a protocol with a 1 percentage
point noninferiority margin, 95% cluster-ratio floor and 10,000 paired ligand-bootstrap
samples. Raw unfiltered mean RMSD was not the rejection criterion in this new protocol.

| Million-output quality count | Strict-FP32 reference | Triton candidate |
| --- | ---: | ---: |
| Generation successes | 1,000,000 | 1,000,000 |
| Core geometry mask passing | 999,800 | 999,802 |
| Stricter basic QC mask passing | 997,808 | 997,832 |

The reassessment passed geometry and valid-only cluster noninferiority. For example,
the 95% paired interval for the stricter QC yield difference was −0.000020 to
+0.000097 as fractions, and all 1,000 ligands remained assessable. Diversity used
up to 80 valid conformers per ligand per mask, not all pair combinations of all
1,000 draws. At 0.5 Å, mean bidirectional candidate/reference coverage on the core
geometry samples was about 99.106%.

This is evidence under a **different, explicitly documented assessment**, not a
retroactive pass of the original gate, statistical identity, per-conformer coordinate
parity, or validation of every physical property. The reassessment explicitly did
not provide experimental-structure, energy or dedicated coordinate-derived stereo
validation, nor attest to the original mixed-precision kernel execution itself.
Its JSON says `automatic_production_promotion: false`; subsequent production was
a separate operational decision.

For population budgets 1/10/80/100, a filtered pilot compared **255 molecules and
12,124 attempts per method** after excluding one problematic large molecule.
All four tier gates passed. At budget 100, sampled pairwise RMSD was **2.088657 Å
Triton versus 2.089157 Å reference**. This supported the smaller-molecule production
path, not an assertion that every population conformer was physically valid.

Sources: the preserved original quality audit and
`loqi-megakernel-10631-quality-reassessment-v1/FINAL_REPORT.json`, plus native
`loqi-qwen10-lt128-v1/quality.json`.

## 5 Population index and actual budgets

Population preparation consumed the immutable Qwen campaign files, verified their
hashes, retained the `ch34_...` identities and original prompt strings, and assigned
exactly one tenth of their budgets. It did not sample only 10% of the molecules.

The source index is
`chembl34-parent-isomeric-explicit-encodable-stereo-v4`, whose supplied Qwen SMILES
file has SHA256
`dad7e67a62745b71065a9881614f860183be072d04b0ab54d80d90c11c54f91e`.
The campaign manifest SHA256 is
`abdd7f7e039db0896a474090c7f42e57b75c87184754c7a20cd1f4cb3fb90630`.
This is the 1,763,929-structure Qwen-compatible subset, not all 1,769,245 upstream
master structures or the entire official ChEMBL release. The 5,316 upstream
Qwen-incompatible omissions were not automatically added to this LoQI campaign.
See the [Qwen reproducibility report](../final_qwen_generation_reproducibility_report.md)
for the source-index contract.

| Strict rotatable bonds | Structures | LoQI attempts per structure | Saved generation records | Sealed shards |
| --- | ---: | ---: | ---: | ---: |
| 0–2 | 243,885 | 1 | 243,885 | 977 |
| 3 | 218,893 | 10 | 2,188,930 | 877 |
| 4 | 266,345 | 80 | 21,307,600 | 1,067 |
| 5+ | 1,034,806 | 100 | 103,480,600 | 4,148 |
| Total | 1,763,929 | — | 127,221,015 | 7,069 |

Together with the completed 1,272,210,150-attempt Qwen campaign, this is an exact
10:1 Qwen-to-LoQI attempt ratio, approximately **90.91% Qwen /9.09% LoQI** of the
combined attempts. It is not exactly 90/10 of the combined total.

Unlike Qwen production, **LoQI calls `Chem.AddHs`** and outputs the full explicit-H
graph. The wrapper canonicalizes/reparses input SMILES through its author-derived
`prepare_molecule` path. Therefore, matching ligand IDs does not make LoQI's atom
rows identical to Qwen's atom rows. The exact canonicalization/explicit-H graph
contract must be used to reconstruct LoQI coordinates or establish a cross-model
atom mapping. The no-`AddHs`, modern-stereo, original-atom-order Qwen contract must
not be silently asserted for this different pipeline.

The cohort was split at **128 atoms including the hydrogens added by LoQI**:

| Population part | Structures | Attempts | Shards | Generation array |
| --- | ---: | ---: | ---: | --- |
| Fewer than 128 atoms | 1,759,169 | 126,760,209 | 7,042 | 10639, 450 tasks |
| At least 128 atoms | 4,760 | 460,806 | 27 | 11609, 15 tasks |
| Union | 1,763,929 | 127,221,015 | 7,069 | 465 tasks |

The complement includes **343 structures with exactly 128 atoms**, 4,141 with
129–150 atoms and 276 with 151–172 atoms. They were not permanently excluded:
the smaller-molecule run's 4,760 omissions were subsequently covered by the second run.

Sources: both population `plans/tasks.json`, `prepare.py`, manifest checks and
`verification-summary.json`; the observation snapshot records their native hashes.

## 6 Production implementation and launch

Both parts ran one complete LoQI replica per GPU, **not tensor parallelism**.
Tasks requested one B200, eight CPU cores, 48G host memory and a four-hour limit.
Observed main allocations were all on `b200-4c`, with at most four active generation
GPUs. This was not an eight-GPU production run like the Qwen allocation design.

Preparation divided the smaller-molecule input into up-to-4,000-row tasks derived
from the 66 Qwen job files, then sorted each task by decreasing total atom count
and ID. Within each task, the model remained resident and each ligand received
its complete budget. Output sealed after groups of up to 256 ligands. The 15
large-molecule tasks were grouped by budget and balanced using quadratic atom-count
work estimates for the 100-attempt tier.

The population adapter's batch rule used reference size **105**, reference batch
1,024 and cap 1,024. Its maximum per-ligand production budget was only 100, so
the population request shape differed from the million benchmark's 1,000-per-ligand
shape. It retained 25 diffusion steps, self-conditioning, stereo graph features
and no energy postprocessing. Stable attempt seeds and batch seeds came from the
frozen `pilot.identity` implementation; the batch seed depends on ordered attempt
seeds and batch size. Qwen's separate 31-bit seed formula is not LoQI's formula.

For `N < 128`, the actual implementation was the custom mixed-precision Triton
engine with static workspace/CUDA Graphs. For `N >= 128`, the complement engine
selected strict IEEE FP32/no TF32, a two-pass FP32 edge GraphNorm and a memory
guard of at most roughly 4.5 million directed batch edges. Its batch cap scales
as `floor(4,500,000 / (N × (N−1)))`. This avoided relying on FP16 range for unstable
large-molecule trajectories.

Both production YAMLs still say `precision: float32` and `execution: eager`.
**Those strings are insufficient to identify the actual arithmetic or GPU engine.**
`generate.py` instantiates `MegakernelLoqiGenerator`; the custom adapter and copied
engine files determine the real path. The historical files named `*_v7.py` contain
the implementation described as v9, so the filename alone is also not a version pin.

The two production roots are:

```text
/mnt/fs2/casf-chembl34/experiments/loqi-qwen10-lt128-v1
/mnt/fs2/casf-chembl34/experiments/loqi-qwen10-ge128-v1
```

Their wrapper/reader dependency is the source snapshot at
`/mnt/fs2/casf-chembl34/node-runtime/b200-4c/source/2b4861c38c1a364fcd9045f2ca44e0d4c3bfa84d`.
The environment is `node-runtime/b200-4c/envs/loqi`, whose recorded package-lock
hash is `b031fdca1d3bb848dc01d98b58450468dae02717ec3d866746456726e064ff8e`.

A read-only environment inventory on 3 December observed Python 3.12.3, Torch
2.12.0, Triton 3.7.0, NumPy 2.5.5, RDKit 2026.3.3, torch-geometric 2.8.0 and
PyArrow 26.0.1. Its current Python build string is November 25. This is a current
inventory, not proof that an unchanged interpreter binary was used historically;
it must not be substituted for a full historical environment/build attestation.
It is also a different environment from Qwen's Torch 2.14/RDKit 2026.9.2 stack.

## 7 Estimated cost versus actual production

The tiered pilot projected **86.139832 B200 GPU-hours** for the entire cohort, with
a ligand-bootstrap interval of **73.480139–105.925528 hours**. Its tier estimates
were approximately 3.96 /4.10 /10.12 /67.95 GPU-hours for budgets 1/10/80/100.
The filtered small-molecule handoff subsequently quoted approximately **78
GPU-hours plus worker startup**. These supersede the other campaign's earlier
100M/170M uniform-budget projections for predicting this specific tiered run.

Fresh read-only `sacct -X` accounting for generation arrays 10639 and 11609 gives:

| Production part | Main allocations | First start UTC | Last end UTC | Elapsed hours | Allocated B200 GPU-hours |
| --- | ---: | --- | --- | ---: | ---: |
| Smaller molecules | 450 | Nov 30 23:32:20 | Dec 1 21:18:36 | 21.771111 | 83.261667 |
| Large-molecule complement | 15 | Dec 1 21:44:59 | Dec 1 23:27:18 | 1.705278 | 6.706111 |
| Union including the gap | 465 | Nov 30 23:32:20 | Dec 1 23:27:18 | 23.916111 | 89.967778 |

All 465 generation allocation records are `COMPLETED`; each actually allocated one
B200. Their child `.batch`/step rows were not counted again. The union had **four
GPUs at peak**, not eight or sixteen. Its elapsed resource timeline was 76,149 s
with four GPUs, 5,823 s with three, 774 s with two, 271 s with one, and 3,081 s
with no generation allocation. The integral agrees with 89.967778 GPU-hours.

Combined actual production cost was approximately **4.44% above the 86.14-hour
pilot point estimate**, within the stated bootstrap range. The smaller-molecule
part was about 6.75% above its later 78-hour estimate before startup allowances.
The bootstrap range reflects that pilot's resampling assumptions, not a guaranteed
operational bound.

The 89.97 GPU-hours include the two population generation arrays and their startup
time. They exclude optimization campaigns, million benchmarks, pilot/test jobs,
CPU verification and later structural analysis. In particular, this number does
not claim all research exploration or failed qualification was free. A combined
research-wide accounting across both optimization campaigns has not been established
by these two arrays.

The smaller-molecule verifier reported complete at **Dec 1 21:19 UTC** and the
complement at **23:28 UTC**. Verification timestamps are distinct from generation
allocation end times. No new GPU work was launched to obtain these statistics.

Sources: native `loqi-qwen10-pilot-20261201/estimate.json`, the two population
handoffs/verification summaries, and the exact accounting query preserved in the
observation snapshot.

## 8 Final output and actual storage

The final native output union contains:

| Quantity | Smaller molecules | Large complement | Total |
| --- | ---: | ---: | ---: |
| Structures | 1,759,169 | 4,760 | 1,763,929 |
| Saved successful attempts | 126,760,209 | 460,806 | 127,221,015 |
| Recorded generation failures | 0 | 0 | 0 |
| Sealed shards | 7,042 | 27 | 7,069 |
| Payload bytes | 82,536,210,986 | 723,970,009 | 83,260,180,995 |
| Coordinate atom rows | 7,016,995,096 | 63,306,685 | 7,080,301,781 |
| Raw float32 coordinate bytes | 84,203,941,152 | 759,680,220 | 84,963,621,372 |

Stored shard payload is **83.26 GB /77.54 GiB**, excluding logs, caches, environments,
input manifests and later analyses. The payload-size figures were freshly summed
from the three real files per sealed shard; coordinate-row totals were summed from
their metadata. This does not claim a fresh full-payload checksum audit.

Every structure has at least one successful generation record, since even the
smallest budget is one and no generation failures were recorded. These are not
counts of unique conformational basins, low-energy structures, physically valid
geometries, or independently verified 3D stereoisomers. No deduplication or
failure top-up was needed to obtain these terminal counts.

The actual storage format is **binary_v1**, not Qwen's SDF/Zarr/Parquet schema:

```text
outputs/<task-name>/shard-<start>/
  shard.json
  attempts.npy
  coords.f32.zlib
```

`shard.json` retains topology IDs, prompt information, atom counts, budgets, target
ordinals, configuration, timing and checksums. `attempts.npy` retains method-local
attempt index, seed, terminal status, target ordinal and coordinate slices.
`coords.f32.zlib` stores flat float32 XYZ triples with lossless zlib level-1
compression. The 7,069 directories contain **21,207 shard payload files**.

The configuration label `production_storage: parquet_zarr_v1` is another field
that must not override direct inspection of the actual output. The production
launcher called `run_shard`, which wrote these binary shards. There are no FSQ
token streams, and no SDF connection table per conformer in this output.

Use the pinned reader:

```python
from casf_benchmark.pilot.storage import read_binary_shard

metadata, records, xyz = read_binary_shard(shard_path)
# For a successful record rec:
start = int(rec["coord_offset"])
count = int(rec["coord_atoms"])
conformer_coordinates = xyz[start:start + count]
```

Join through the shard's target metadata and attempt index. To attach a molecular
graph, reproduce the frozen LoQI canonicalization and explicit-H preparation/atom
ordering, or use a verified derived topology. Do not assign these all-H coordinates
to Qwen's topology by row number or assume that Qwen's no-`AddHs` policy applies.

## 9 Verification scope and outstanding quality caveats

The two population CPU verifiers checked each task against its exact input rows,
the complete expected shard inventory, topology ordering, per-molecule attempt
indices and budgets, compressed and raw coordinate checksums, offsets, atom counts
and success/failure counts. The native receipts cover **450/450** and **15/15**
tasks. A manifest check additionally records 1,759,169 unique IDs for the smaller
population; the complement's plan covers the 4,760 excluded input structures.

This does not mean every conformer passed a geometry or coordinate-derived stereo
test. In particular, the complement's archived
`plans/test_ge128_report.json` still records **`passed: false`**, with a raw-diversity
ratio of **0.927597** against a 0.95 criterion. Most ordinary paired coordinates
in its 131-atom diagnostic were close, but a few unstable trajectories strongly
changed the unfiltered pairwise statistic. The operational handoff describes the
strict-FP32 implementation, while this preserved legacy test remains failed.
The subsequent successful generation/integrity receipts do not establish a later
pass of that exact diversity gate.

Thus the defensible claims are: all requested output records were generated and
verified for storage integrity; the small-molecule path passed its filtered pilot;
the million saved-output reassessment passed its stated valid-only protocol.
There is **no demonstrated full-population physical-quality or stereo pass rate**
in these generation receipts, and no claim here that the large-molecule legacy
non-regression concern was completely resolved. Separate structural-analysis
receipts exist at YSU, but are not substituted for a finalized full-population
quality assessment or compared directly with Qwen's different quality protocol.

The complete native output was observed under the two Firebird roots above. A
YSU copy of the large complement exists at:

```text
/mnt/weka/mbedrosian/firebird-artifacts/casf-chembl34/experiments/loqi-qwen10-ge128-v1
```

An equivalent full YSU copy/transfer reconciliation for the 82.54 GB smaller-molecule
population was **not established in this inspection**. The native completion proof
must not be restated as proof that all LoQI population data was durably offloaded
to YSU. Fetching statistics did not transfer or delete the native payloads.

## 10 Reproduction and provenance

Use the LoQI source/environment from the campaign, not the Qwen environment.
The immutable historical reference source at
`2b4861c38c1a364fcd9045f2ca44e0d4c3bfa84d` includes the graph preparation, identity,
attempt schema, binary reader/writer and environment lock. Later compiled BF16
generation used source `c8516fa8678c1688e8e41d66311228fef6009b30`; its million runner
was `94d9af37d69654ae09da3a4c643749a73af5cf53`.

For the selected population engine, retain **both** that base source and the exact
external adapter/engine/kernel files copied into each run. Hashes observed on
3 December were:

| Artifact | Smaller-molecule SHA256 | Large-complement SHA256 |
| --- | --- | --- |
| `engine/loqi_mk_adapter.py` | `d2f978a3e86e2f1618e4c1c931e4168ed021c95c242547f02e917fff96072f37` | `6ddacf9ab5add1998dff54c2cbedd6a883f3acd8f95dffe4dc119752f9c0edf5` |
| `engine/loqi_mk_engine_v7.py` | `9ba3c1c66e4e93b3a1e573c1e7c560ff2b51d2d1f0a15796a3af76cb7dd06f69` | `9478af16790b2ae27eb68cdfb43765cc68c7613b8d39e3c15396bdf0f1c60649` |
| `engine/loqi_mk_kernels_v7.py` | `2fc2afa15337d1e04cb7dd88d0f137559827d194ac68df4bf9ef3c595787cc60` | Same |
| `config.yaml` | `a2592d018b01266c3e9e439fd7520b2ea83b2198746417dae435de8e7c5d752f` | Same |

These are observed source-copy identities, not a cryptographic attestation from
every GPU process at historical execution time. Model/config identities, launcher
sources, task manifests, actual engine path and saved output receipts together are
needed to interpret the run; a bare Git clone or YAML file is insufficient.

To reproduce the workflow:

1. Obtain the exact checkpoint/config/prior and verify their hashes. Restore the
   base source, LoQI environment lock and the correct population-specific external
   engine files. Keep model/cache/temp paths on project storage.
2. Reuse the exact Qwen campaign manifests rather than rebuilding a new chemical
   index. Verify input hashes, IDs, RDKit preprocessing, added-H atom counts and
   one-tenth budgets. Retain both sides of the 128-atom partition.
3. Use a new output root/run identity. Match 25 diffusion steps, preprocessing,
   explicit-H atom order, batch/seed construction and arithmetic; a different batch
   size can give a different stochastic trajectory even with stable attempt seeds.
4. Qualify both the smaller-molecule and large-complement paths under an explicit
   quality protocol. Preserve the historical failures and distinguish strict-FP32
   code selection from proven per-output or ensemble parity.
5. Submit bounded one-GPU tasks with controlled concurrency, seal complete shards,
   resume only from validated output and run an independent full input/count/offset/
   checksum verifier. Do not change scientific handling to hide a failed quality gate.
6. Record allocation-level accounting separately from worker makespan, warm time,
   CPU verification, transfer and optimization costs. Require explicit destination
   checksum/coverage reconciliation before claiming a complete offloaded copy.

The observation snapshot contains native hashes for both task plans, verifiers,
generators and receipt summaries. It also preserves these local evidence identities:

| Evidence relative to the YSU experiments root | SHA256 |
| --- | --- |
| `loqi-million-benchmark-v4/BENCHMARK_REPORT.json` | `43b2df34631337f7628b57e469e673dc805667a7b321234f0cf090ed84a5bb5a` |
| `loqi-million-production100-v1/BENCHMARK_REPORT.json` | `e6ef3b1aa5756e45ef01c270bf606a30f03f675598a4f3d7bc65af94875160d6` |
| `loqi-production100-campaign-v1/FINAL_REPORT.json` | `c4361f7f485bd15a318de0f6e709eb64ed3b79bcda850fc198aa812b6f5c30a0` |
| `loqi-megakernel-10631-quality-reassessment-v1/FINAL_REPORT.json` | `d72f85653e8844446d35759f4ec8042662f2125c0b50755c0406cbb0fb61154d` |
| `loqi-qwen10-ge128-v1/plans/test_ge128_report.json` | `75f17807946eeda8c0b7080970e45d9c7b4215719b2de67d40d468b5dadce69e` |

Reporting checks reconciled count arithmetic and GPU-time integration, verified
the cited local report hashes and historical Git identities, and used the actual
native pinned binary reader on one 96-attempt large-complement shard. That bounded
check recovered 13,585 finite float32 coordinate rows with consistent attempt
slices. It did not run a model, repeat the full population audit, or change the
canonical outputs.

The final result is a completed **raw LoQI population ensemble for the full supplied
index**, with substantially faster generation through the Triton campaign, explicit
precision/large-molecule variants, and a different hydrogen/storage contract from
Qwen. Its output count is complete; physical-quality and durable-transfer claims
must stay within the scopes of their separate evidence.
