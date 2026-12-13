# ChEMBL 34 Qwen generation reproducibility report

Report date: 3 December 2026. Historical run times are UTC.

## Summary and results

**Completed:** 1,763,929 indexed structures, **1,272,210,150 terminal attempts** and
**1,260,709,741 saved, raw geometries**. Production used **519.48 allocated B200
GPU-hours** and produced **480.64 GB** of sealed payload. On the fixed four-B200
million-attempt benchmark, V22 was **13.585× faster** than basic Hugging Face
generation, using the same checkpoint and FSQ coordinate decoder.

These are unminimized model outputs, not energy-selected or deduplicated
conformers. There were 11,500,409 recorded output failures and 645 structures with
no accepted geometry. Attempt budgets were completed without topping up failures.

| Final campaign result | Value |
| --- | ---: |
| Indexed structures | 1,763,929 |
| Terminal attempts | 1,272,210,150 |
| Saved geometries | 1,260,709,741 |
| Parser/graph/finite-coordinate acceptance | 99.0960% |
| Recorded failures | 11,500,409 |
| Structures with no accepted geometry | 645 |
| Sealed shards | 896 |
| Shard payload | 480,641,874,530 bytes; 480.64 GB / 447.63 GiB |
| Allocated production compute | 519.482222 B200 GPU-hours |
| Production span | 30 Nov 22:14:53–3 Dec 08:14:13 UTC; 57.988889 h |

**Resource caveat:** each allocation requested eight GPUs, but two allocations
overlapped after an external array-throttle change: **16 GPUs at peak**. The
57.99-hour result is not a continuously serial eight-GPU benchmark. Compute
includes production failures/recovery but excludes optimization and prelaunch
qualification. Acceptance is not a physical-quality or uniqueness score.

## Optimization: vanilla to V22

The vanilla implementation used Hugging Face autoregressive generation and
scalar coordinate decoding. V22 used vLLM scheduling, batched FSQ decoding,
generation/decoder overlap, final-only result delivery, deferred CUDA setup and
qualified allocation/cache settings. This was an implementation optimization,
not model retraining or a reduction in attempts.

![Qwen runtime from basic Hugging Face to V22 on the fixed million-attempt workload](reproducibility/figures/qwen_runtime.svg)

Figure 1. Measured milestones on four B200s. All rows contain 1,000,000 attempts;
startup is included and compiler caches were reused. Metadata preparation is
included when recorded. These are full-run bundle comparisons, not a controlled
single-factor ablation. [Figure data and rebuild instructions](reproducibility/README.md).

| Matched benchmark | Basic Hugging Face | V22 |
| --- | ---: | ---: |
| Million-attempt wall time | 6,607.736 s | 486.391 s including metadata preparation |
| Speedup against vanilla | 1× | 13.585× |
| Original/replay V22 Slurm duration | — | 466.419 / 468.424 s under that separate timing scope |
| Historical workload replay | — | 1,000,000 outputs bitwise identical to saved V22 reference |

Numerical agreement with the scalar FSQ decoder was qualified separately:
maximum component drift was 0.013947845 Å, above the preferred 0.01 Å target but
within the 0.05 Å gate; no robust chiral flips were found relative to that decoder.
This does not establish that every output satisfies the requested molecular stereo.
See the [numerical and scientific qualification](reproducibility/qwen_technical_appendix.md#5-numerical-fidelity-and-scientific-quality).

## Production policy and implementation

The exact input was `chembl34-parent-isomeric-explicit-encodable-stereo-v4`,
not all of official ChEMBL 34. Each line retained canonical isomeric SMILES and
its `ch34_...` resolved ID. No input re-enumeration, protonation expansion,
hydrogen addition/removal, minimization or energy selection was applied.

| Strict rotatable bonds | Structures | Attempts per structure | Terminal attempts | Saved geometries |
| --- | ---: | ---: | ---: | ---: |
| 0–2 | 243,885 | 10 | 2,438,850 | 2,416,491 |
| 3 | 218,893 | 100 | 21,889,300 | 21,739,326 |
| 4 | 266,345 | 800 | 213,076,000 | 211,554,269 |
| 5+ | 1,034,806 | 1,000 | 1,034,806,000 | 1,024,999,655 |
| Total | 1,763,929 | — | 1,272,210,150 | 1,260,709,741 |

| Implementation contract | Qualified setting |
| --- | --- |
| Model | Qwen3 ~1.7B CoordToken checkpoint step 41054, not step 28320 |
| Engine | vLLM 0.34.0; BF16 model; independent GPU replicas |
| Scheduling | 2,048 active sequences; 4,096 batched tokens; 2,048 context; prefix cache off |
| Sampling | Temperature 1; top-p 1; top-k 50; max 1,000 new tokens; per-attempt deterministic seeds |
| FSQ decoding | FP32, TF32/high; graph batch width 256; generation/decode overlap |
| Decomposition | 66 logical jobs; size-coherent groups; eight GPU workers per allocation |
| Durability | Sealed shards, checksums, destination verification/receipts, bounded source cleanup |
| Source identities | V22 `b83a5137c8769c7d250f616da323a4f8fc3282f2`; original wrapper `64c7a1e4bb0bc4071349e239d8ed4aa0559e1677` |

The final 5,254-molecule tail of job 65 required a qualified stale-output scheduler
fix and a smaller grouping setting; its earlier 9,552-molecule prefix was retained.
The result is therefore not exclusively an untouched V22 execution. Exact stop
tokens, seed derivation, decoder/checkpoint hashes, environment builds, scheduler
patches and launch commands are in the
[technical appendix](reproducibility/qwen_technical_appendix.md).

## Estimate versus actual

![Qwen planned versus actual production compute and payload storage](reproducibility/figures/qwen_production.svg)

Figure 2. Pilot extrapolation versus production accounting. The ideal estimate
assumed linear scaling to eight GPUs; actual resource use included overlap up to
16 GPUs and a different tiered/size-grouped workload. Lower GPU-hours cannot be
attributed to another isolated inference-engine speedup.

| Quantity | Planning estimate | Recorded production |
| --- | ---: | ---: |
| Ideal eight-GPU wall | 85.94 h | Not measured as a serial eight-GPU run |
| Operational elapsed time | 4–6 days | 57.99 h |
| Allocated B200 GPU-hours | 687.55 | 519.48 |
| Canonical shard payload | 550–850 GB | 480.64 GB |

## Final output and how to use it

Canonical completed run on YSU:

```text
/mnt/weka/mbedrosian/firebird-artifacts/casf-chembl34-final/chembl34-qwen-v22-v4-final
```

The dataset under `generated_dataset/shards/` stores **one SDF topology per
structure**, flat **float32 XYZ coordinates in Å in Zarr v2**, and **Parquet
ensemble/attempt/failure tables**. It does not duplicate an SDF connection table
for every geometry. Joins preserve resolved ID, method and attempt identity.
All failed token sequences and a 1-in-10,000 successful-token sample are retained.
See the [schema](reproducibility/qwen_technical_appendix.md#10-storage-schema-and-durable-offload)
and [reconstruction example](reproducibility/qwen_technical_appendix.md#12-reading-and-reconstructing-the-raw-output).

Both unrestricted completion/coverage and coordinate audits passed; all 896
destination receipts reconciled. Source duplicates were reclaimed under receipts;
the canonical YSU data remain intact. The
[checked-in receipt content](reproducibility/qwen_campaign_complete.json) and
[full evidence identities](reproducibility/qwen_technical_appendix.md#evidence-needed-to-verify-this-result)
make the reported totals traceable without launching generation or another full audit.

## Implementation and reproducibility details

The complete technical narrative is preserved in the
[Qwen technical appendix](reproducibility/qwen_technical_appendix.md), including:

- [Input/index identity and model representation](reproducibility/qwen_technical_appendix.md#1-scientific-scope-and-input-identity).
- [Optimization milestones and every frozen V22 setting](reproducibility/qwen_technical_appendix.md#4-optimization-from-the-baseline-to-v22).
- [Qualification and numerical/scientific limits](reproducibility/qwen_technical_appendix.md#5-numerical-fidelity-and-scientific-quality).
- [Production decomposition and launch](reproducibility/qwen_technical_appendix.md#7-production-decomposition-and-execution).
- [Failures, recovery, interpreter drift and exact tail patch](reproducibility/qwen_technical_appendix.md#9-failures-and-recovery-during-production).
- [Environment staging, pinned revisions, audit commands and evidence hashes](reproducibility/qwen_technical_appendix.md#13-reproducing-the-workflow).

Also available: the [operational runbook](final_qwen_generation_runbook.md),
[historical validation report](final_qwen_generation_validation_20261130.md),
[figure/evidence guide and source capsule](reproducibility/README.md), and
[LoQI companion report](loqi_generation_reproducibility_report.md). Qwen and LoQI
have different hydrogen, arithmetic, timing and acceptance contracts; their raw
throughput numbers are not a controlled cross-model comparison.
