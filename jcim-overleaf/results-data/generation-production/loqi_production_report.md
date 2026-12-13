# LoQI optimization and population generation reproducibility report

Report date: 3 December 2026. Historical run times are UTC.

## Summary and results

**The custom Triton/CUDA Graph campaign won the measured throughput comparison.**
Its four-B200 million-attempt allocation took **9 min 32 s**, versus **24 min 42 s**
for the other campaign's compiled BF16 path: **2.591× faster at the same allocation
timing scope**.

The subsequent population run covered **1,763,929 structures**, saving
**127,221,015 generation records** in **83.26 GB**, using **89.97 allocated B200
GPU-hours** and four GPUs at peak. The budget was **one tenth of each Qwen budget**,
not a fresh 1,000 attempts per molecule.

**Important qualifications:** the Triton million run wrote its complete output but
failed its original legacy quality gate. A later, separate full-cohort reassessment
passed a different protocol. Production also used a distinct strict-FP32 path for
4,760 large molecules, whose saved legacy diversity test remained failed.
Generation completion is not a declaration that all saved geometries are physically
valid, unique, low-energy or stereochemically correct.

| Final campaign result | Value |
| --- | ---: |
| Indexed structures | 1,763,929 |
| Successful generation records | 127,221,015 |
| Recorded generation failures | 0 |
| Structures with at least one generation success | 1,763,929 |
| Sealed shards / payload files | 7,069 / 21,207 |
| Shard payload | 83,260,180,995 bytes; 83.26 GB / 77.54 GiB |
| Allocated production compute | 89.967778 B200 GPU-hours |
| Main allocations / fleet peak | 465 one-GPU tasks / 4 B200s |
| Production span | 30 Nov 23:32:20–1 Dec 23:27:18 UTC; 23.916111 h |

Production cost excludes optimization, pilot, CPU audit and later analysis jobs.
The native population is complete; a complete YSU offload of the 82.54 GB
smaller-molecule part **has not been established** by the retained evidence.

## Two optimization campaigns, compared correctly

The vanilla reference used upstream eager LoQI graph-conditioned diffusion with
25 steps. One campaign optimized PyTorch graph operations, compilation, precision
and cross-ligand packing. The other replaced hot operations with custom Triton
kernels and CUDA Graph replay. They shared the checkpoint, but not the execution
implementation or final arithmetic.

![LoQI million-attempt allocation times across the compiled and Triton campaigns](reproducibility/figures/loqi_runtime.svg)

Figure 1. Million-attempt allocations on four B200s. The compiled and Triton
workloads had different request compositions; this is not a single-factor ablation.
All bars use allocation time, not an inconsistent mixture of allocation and worker
time. [Data and rebuild instructions](reproducibility/README.md).

| Measured stage | Attempts | Four-B200 allocation time | Allocated GPU-hours |
| --- | ---: | ---: | ---: |
| Upstream eager reference | 200,000 | 36m26s | About 2.429 |
| Earlier compiled reference | 1,000,000 | 82m50s | 5.522222 |
| Factored strict-FP32 implementation | 1,000,000 | 67m25s | 4.494444 |
| Compiled BF16 + packed runner | 1,000,000 | 24m42s | 1.646667 |
| Custom Triton + CUDA Graphs | 1,000,000 | 9m32s | 0.635556 |

There was **no measured million-attempt vanilla eager run** in this comparison.
The Triton worker makespan was 443.339 s and generation-only maximum about
364.573 s; neither should be compared directly to the BF16 allocation's 1,482 s.
The matched allocation gains were **2.591× versus BF16** and **7.072× versus
the 4,045 s strict-FP32 reference**, not the earlier projected 10×-plus gain.

| Implementation dimension | Compiled PyTorch campaign | Selected Triton path |
| --- | --- | --- |
| Hot-path changes | Factored graph operations, compilation, packing, bounded async writing | Fused custom kernels, reusable buffers, CUDA Graph replay |
| Final arithmetic | BF16 with selected FP32 operations | FP16 tensor-core operations, FP32 accumulation, selected TF32 |
| Request composition | Equal-atom-count ligands packed together | One ligand identity per adapter call |
| Large molecules | Not the final population engine | Separate strict-IEEE-FP32 complement at 128+ atoms |
| Historical source | Git-pinned campaign code | Base Git source **plus exact external engine/kernel copies** |

The original million gate reported mean sampled RMSD 1.909377 Å versus 2.022533 Å,
below its 95% threshold. The later reassessment compared all 1,000 ligands, found
999,802/1,000,000 passing its core geometry mask and 997,832 passing stricter basic
QC, and passed valid-only diversity noninferiority. It neither rewrote coordinates
nor retroactively passed the original gate. See
[quality protocols and limits](reproducibility/loqi_technical_appendix.md#4-quality-gates-and-why-the-original-failure-remains-relevant).

## Actual population policy and execution

The same supplied Qwen-compatible v4 index and resolved IDs were used. LoQI budgets
were 1/10/80/100 versus Qwen's 10/100/800/1,000. The resulting combined attempt mix
is **90.91% Qwen / 9.09% LoQI**, not exactly 90/10.

| Strict rotatable bonds | Structures | LoQI attempts per structure | Saved generation records |
| --- | ---: | ---: | ---: |
| 0–2 | 243,885 | 1 | 243,885 |
| 3 | 218,893 | 10 | 2,188,930 |
| 4 | 266,345 | 80 | 21,307,600 |
| 5+ | 1,034,806 | 100 | 103,480,600 |
| Total | 1,763,929 | — | 127,221,015 |

Unlike Qwen, the frozen LoQI preprocessing **adds hydrogens** after its canonical
reparse. The size split below is therefore measured **after adding hydrogens**.
LoQI is direct coordinate diffusion: it does not use the Qwen FSQ tokenizer.

| Population path | Structures | Outputs | Allocations | B200 GPU-hours | Payload GB |
| --- | ---: | ---: | ---: | ---: | ---: |
| Fewer than 128 atoms; Triton mixed precision | 1,759,169 | 126,760,209 | 450 | 83.261667 | 82.536 |
| At least 128 atoms; strict IEEE FP32 | 4,760 | 460,806 | 15 | 6.706111 | 0.724 |
| Total | 1,763,929 | 127,221,015 | 465 | 89.967778 | 83.260 |

Both generation arrays completed, peaking at four one-GPU tasks at once.
The large complement was not excluded from the final index. It used disabled
TF32, dynamic edge limits and a two-pass EdgeGraphNorm implementation rather than
the smaller-molecule path. Its legacy test recorded diversity ratio 0.927597
against a 0.95 requirement: the quality caveat remains unresolved.

Exact batch rules, graph preparation, checkpoint/config/prior hashes, seeds,
arithmetic, task decomposition and source identities are in the
[implementation appendix](reproducibility/loqi_technical_appendix.md#6-production-implementation-and-launch).
A YAML label saying `float32` or `eager` does not identify the actual custom
engine arithmetic.

## Estimate versus actual

![LoQI pilot compute estimate versus actual production and outputs by budget](reproducibility/figures/loqi_production.svg)

Figure 2. Actual 89.967778 B200 GPU-hours were **4.44% above** the tiered pilot
estimate of 86.139832, within its bootstrap interval of 73.480139–105.925528.
That interval describes pilot resampling, not a guaranteed operational bound.
The main and large-complement bars contain generation allocations only.

## Final output and reading contract

Native output roots:

```text
/mnt/fs2/casf-chembl34/experiments/loqi-qwen10-lt128-v1
/mnt/fs2/casf-chembl34/experiments/loqi-qwen10-ge128-v1
```

The actual storage is **binary_v1**, despite a stale configuration label naming
Parquet/Zarr:

```text
outputs/<task-name>/shard-<start>/
  shard.json
  attempts.npy
  coords.f32.zlib
```

The JSON stores target/identity/topology metadata and checksums; the NumPy table
stores per-attempt identity, seeds, status and coordinate slices; the zlib level-1
stream stores losslessly compressed **float32 XYZ triples in Å**. There are
7,080,301,781 coordinate atom rows. Use the pinned `read_binary_shard` reader and
the [coordinate slicing example](reproducibility/loqi_technical_appendix.md#8-final-output-and-actual-storage).
There is no FSQ token stream or SDF connection table per conformer. Recreate LoQI's
exact all-H graph/atom ordering; do not attach coordinates to Qwen's topology by row.

Existing native verifiers passed index/budget/offset/checksum completeness.
Report preparation freshly inspected metadata and file sizes, checked cited
evidence hashes and read one 96-attempt shard; it did **not** rehash every coordinate
payload or establish full physical QC. A large-complement YSU copy was found, but
the complete smaller-molecule offload was not established. See
[verification and transfer limits](reproducibility/loqi_technical_appendix.md#9-verification-scope-and-outstanding-quality-caveats).

## Implementation and reproducibility details

The complete [LoQI technical appendix](reproducibility/loqi_technical_appendix.md)
preserves both campaigns' histories, settings, timings, quality gates and output
interpretation. Important entry points are:

- [Vanilla model and checkpoint identity](reproducibility/loqi_technical_appendix.md#2-vanilla-loqi-and-the-model-identity).
- [Exact optimization changes and timing scopes](reproducibility/loqi_technical_appendix.md#3-optimization-history-and-measured-timings).
- [Actual generation policy, preprocessing and launch](reproducibility/loqi_technical_appendix.md#5-population-index-and-actual-budgets).
- [Estimate/accounting derivation](reproducibility/loqi_technical_appendix.md#7-estimated-cost-versus-actual-production).
- [Pinned source/environment and reproduction procedure](reproducibility/loqi_technical_appendix.md#10-reproduction-and-provenance).

The [observation snapshot](loqi_generation_evidence/observed_statistics_20261203.json)
pins receipts, native source hashes and accounting. The
[reproducibility guide and source capsule](reproducibility/README.md) retain the
otherwise external population adapters, engines, kernels and launchers. The
[Qwen companion report](final_qwen_generation_reproducibility_report.md) covers
a different hydrogen/storage/acceptance contract; these headline rates are not
a controlled cross-model comparison.
