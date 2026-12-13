# Qwen technical appendix

[Back to the Qwen summary and results](../final_qwen_generation_reproducibility_report.md).
This appendix preserves the complete technical report, including settings,
evidence, failures and limitations.
See also the [figure/evidence guide and runtime source capsule](README.md).

Report date: 3 December 2026. All run timestamps below are UTC.

The campaign completed all scheduled budgets for **1,763,929 indexed structures**:
**1,272,210,150 terminal attempts**, producing **1,260,709,741 raw, unminimized
geometries** and **11,500,409 recorded model-output failures**. The canonical result
contains **896 sealed shards /480,641,874,530 payload bytes**, with both unrestricted
coverage and coordinate audits passing. Exactly **645 structures** produced no
accepted geometry; their topologies and complete failed budgets remain in the data.

On the fixed four-B200 million-attempt benchmark, ordinary Hugging Face generation
took **6,607.736 seconds**. The selected V22 implementation took **486.391 seconds
including metadata-cache preparation**, a **13.585-fold measured speedup**. This was
a systems optimization of the same checkpoint and decoder, not model retraining,
minimization, energy selection, or a reduction in the number of attempts.

Production generation spanned **57.989 elapsed hours** and consumed **519.482
allocated B200 GPU-hours**, including production failures and recoveries but excluding
the earlier optimization and prelaunch qualification campaigns. Every allocation
requested eight GPUs, but an externally increased array throttle produced periods
with two allocations running together: **16 GPUs at peak**. Consequently, the elapsed
time must not be described as a continuously serial eight-GPU benchmark.

The authoritative final receipt is `CAMPAIGN_COMPLETE.json` under:

```text
/mnt/weka/mbedrosian/firebird-artifacts/casf-chembl34-final/chembl34-qwen-v22-v4-final
```

The following sections distinguish the measured optimization benchmark, production
execution, scientific acceptance, storage integrity, and reproducibility requirements.

## 1 Scientific scope and input identity

The input was the supplied Qwen-compatible index, not an unfiltered official ChEMBL
release and not the entire ChEMBL3D dataset:

```text
Index version: chembl34-parent-isomeric-explicit-encodable-stereo-v4
Original input:
  /mnt/weka/mbedrosian/data/chembl_34/generation_index_v4_explicit_encodable_stereo/generation_smiles_qwen_compatible.smi
Format: <canonical isomeric SMILES> <resolved_id>
Rows: 1,763,929 unique structures
SHA256:
  dad7e67a62745b71065a9881614f860183be072d04b0ab54d80d90c11c54f91e
Example:
  CCNCC ch34_070d85ddd27b46d448b44225
```

The complete upstream master contains 1,769,245 structures. Its Qwen subset omits
5,316 structures because their stereochemistry cannot be represented by the current
Qwen/FSQ vocabulary. No stereochemistry was stripped to force compatibility. The
generation campaign added no further eligibility filter and did not modify the index.
These counts describe the curated supplied structures, not a claim that every
official ChEMBL compound is a small druglike molecule.

RDKit used modern stereo perception and preserved explicit hydrogen atoms:

```python
Chem.SetUseLegacyStereoPerception(False)
params = Chem.SmilesParserParams()
params.removeHs = False
mol = Chem.MolFromSmiles(smiles, params)
```

The exact input protonation, tautomer, stereochemistry, atom order and `ch34_...`
identity were preserved. Newly assigned upstream stereochemistry is deterministic
and reproducible, not necessarily experimentally established. No `AddHs`, hydrogen
removal, protonation expansion, stereo enumeration, geometry repair, minimization,
energy ranking, conformer deduplication, or failed-output top-up ran in production.
LOQI was outside this final campaign; the earlier proposed Qwen/LOQI percentage
split is not a description of the delivered dataset.

A generation budget means **attempts**, not a target number of accepted or unique
conformers. Rotatable bonds were calculated with RDKit 2026.09.2 using
`rdMolDescriptors.CalcNumRotatableBonds(mol, NumRotatableBondsOptions.Strict)`.

| Strict rotatable bonds | Structures | Attempts per structure | Scheduled attempts | Logical jobs |
| --- | ---: | ---: | ---: | ---: |
| 0–2 | 243,885 | 10 | 2,438,850 | 1 |
| 3 | 218,893 | 100 | 21,889,300 | 2 |
| 4 | 266,345 | 800 | 213,076,000 | 11 |
| 5+ | 1,034,806 | 1,000 | 1,034,806,000 | 52 |
| Total | 1,763,929 | — | 1,272,210,150 | 66 |

The policy was a user-selected experimental budget, not a proven universal conformer
saturation rule. In particular, 1,000 attempts do not establish 1,000 distinct minima
or exhaustive coverage of a flexible molecule.

Sources: [deployment contract](../../deployment/final_generation/qwen_v22_8xb200.yaml),
[campaign planner](../../src/casf_benchmark/final_generation/campaign.py), and the archived
`provenance/index/` and `provenance/campaign/` in the final run directory.

## 2 Model and coordinate representation

The generator was the approximately 1.7-billion-parameter **Qwen3 CoordToken
checkpoint at step 41054**, bound to the `atom12_reg1` coordinate decoder. The older
step-28320 checkpoint was not the model used for these results.

The archived model configuration specifies `Qwen3ForCausalLM`, 28 layers, hidden
size 2,048, intermediate size 6,144, 16 attention heads, 8 KV heads, head dimension
128, vocabulary size 151,936, and tied input/output embeddings. The safetensors
payload is 6,882,337,973 bytes and stores float32 weights; inference loads Qwen in
BF16. The coordinate decoder runs FP32 with TF32 enabled and float32 matmul precision
`high`. Float32 tensor dtype with TF32 enabled should not be confused with an
FP64 or strict full-mantissa FP32 arithmetic guarantee.

The text prompt is exactly:

```text
[SMILES]<supplied canonical isomeric SMILES>[/SMILES]
```

There are two distinct decoding operations. The Qwen tokenizer maps that prompt and
the generated graph/code stream to token IDs. The FSQ/CoordToken neural decoder then
maps the coordinate codes, conditioned on the graph, to Cartesian coordinates in
angstroms. Ordinary text detokenization alone cannot recover the coordinates.

The accepted stream is bounded by `[CONFORMER]` and `[/CONFORMER]`. Token IDs
147547–151642 represent 4,096 coordinate codes. The strict parser checks the exact
graph fragments and their code boundaries, requires one molecular code plus the
expected atom codes, and falls back to the reference text parser for unfamiliar or
malformed streams. It rejects changed ordered graph tokens, including stereochemical,
charge and hydrogen labels, rather than repairing them.

| Artifact | Historical native location | SHA256 |
| --- | --- | --- |
| Qwen weights | `/mnt/fs2/casf-chembl34/experiments/qwen-paper-throughput-v1/model/model-00001-of-00001.safetensors` | `d21a09fe5931140e1f21f6c7aea0a29e89b8f2e8456d6ed186726e3f75d2ca4d` |
| Coordinate decoder | `/mnt/fs2/casf-chembl34/experiments/qwen-paper-throughput-v1/decoder.pt` | `37e5aa88c6e3de1dc04e87797b24ee1289eabc05b629719e3963301711390b32` |

The small tokenizer/config/export metadata archive does **not** contain these weight
payloads. Reproduction requires obtaining the matching weights separately and
verifying their hashes. The nine-file external Molgen runtime is preserved under
`provenance/molgen-runtime/`, and model/tokenizer metadata under
`provenance/model-metadata/`.

Sources: [V22 specification](../b200_v22/README.txt), [V22 source provenance](../b200_v22/provenance.json),
the frozen `core.py` and `models.py`, and archived model metadata.

## 3 The vanilla implementation

Here, “vanilla” means the **measured basic Hugging Face baseline**, not a hypothetical
single-sequence implementation and not a model without a KV cache.

Four B200s each hosted a complete independent Qwen and coordinate-decoder replica.
The same frozen 1,000-ligand manifest was split by `rank::4`: 250 ligands and
250,000 attempts per GPU. Each ligand received exactly 1,000 attempts overall.

The baseline loaded `AutoModelForCausalLM` in BF16, used PyTorch SDPA attention,
`eval()` and `torch.inference_mode()`, and called Hugging Face `model.generate` with
`use_cache=True`. It repeated a ligand's prompt in ordinary batches of 128, using
left padding to a multiple of eight. For 1,000 attempts this means seven batches
of 128 and a final batch of 104. Generated completions were parsed on the CPU and
passed individually through the FP32 reference `decode_mol` path. It did not use
the later batch-256 captured decoder.

Sampling used temperature 1, top-p 1, top-k 50, at most 1,000 new tokens,
`[/CONFORMER]` stop ID 151672, and suppression IDs 151929–151935. HF used ordinary
batched RNG: one SHA-derived seed at each batch's starting attempt, followed by
row-wise sampling. vLLM later used an explicit seed per attempt. Therefore, even
with the same model and intended sampling distribution, HF and vLLM were **not
expected to emit identical token streams**.

The baseline saved every attempt, token stream, status, seed and float32 coordinate
array in per-ligand NPZ artifacts. Its complete measured wall was **6,607.736 s
(110 min 8 s)** for one million attempts, with **992,306 accepted outputs**.

The frozen benchmark input SHA256 was:

```text
71539306ee3b158abaa0441854a7de6c91b7156590c6c17bdd15aa94ed2a1c78
```

It contained 989 neutral molecules, ten with charge +1 and one with charge +3;
383 contained stereochemistry. These pilot inputs had bracket hydrogen information
but no separate explicit-hydrogen graph nodes. The final v4 cohort required the
additional explicit-H preservation checks described above.

Sources: `HF` and `Decoder.reference` in the frozen `models.py`, baseline orchestration
in `run.py`, and the saved optimization `METHODS_AND_QUALITY.txt`.

## 4 Optimization from the baseline to V22

### Measured milestones

All timings in this table concern the same **four-B200, 1,000-ligand,
one-million-attempt** workload. Each row is a complete measured run, not an
isolated kernel timing. Cache preparation is added where separately recorded.
Compiler caches were reused: “cold” means fresh worker/model startup, not a
first-ever compilation on an empty machine.

| Completed configuration | Full cold wall in seconds | Metadata preparation in seconds | Combined seconds |
| --- | ---: | ---: | ---: |
| Basic Hugging Face plus scalar decoding | 6,607.736 | — | 6,607.736 |
| Earlier vLLM plus scalar decoding | 1,695.282 | — | 1,695.282 |
| Batch-256 decoder with 512 active sequences | 845.556 | — | 845.556 |
| Scalar CUDA graph decoder with 512 sequences | 994.285 | — | 994.285 |
| 1,024 active sequences | 822.559 | — | 822.559 |
| 2,048 sequences and two ligands per group | 792.728 | — | 792.728 |
| Selected generation and decoding overlap | 768.460 | — | 768.460 |
| Separate async engine process | 861.401 | — | 861.401 |
| Package metadata cache bundle | 675.336 | 33.752 | 709.088 |
| NVML and CPU/sampler overhead bundle | 623.200 | 45.910 | 669.110 |
| Backend final-only delivery | 574.869 | 34.388 | 609.257 |
| V19 allocation shortcut and memory/cache settings | 483.070 | 14.486 | 497.557 |
| V22 import and native environment caches | 471.814 | 14.577 | 486.391 |

The changes were not a perfectly controlled single-factor ablation. Several rows
combine settings, earlier experiments used different concurrency configurations,
and the separate engine initially increased startup cost. The table supports
end-to-end comparisons, not a causal percentage gain for every individual hook.
There was one full timing per setting, rather than a distribution of repeated
million-attempt timings.

The saved source table also records slower or unselected configurations: 4,096
sequences with group size four took 802.103 s; group size 32 took 815.932 s;
8,192 sequences with group size 64 took 843.975 s; a no-compile configuration took
798.778 s. Bigger batches were not automatically better. A later prefix-cache-on
full run took **529.681 s including preparation**, compared with V22's 486.391 s.
Stable atom-count ordering in a later benchmark took 496.714 s including preparation
and did not replace the V22 performance reference.

### Generation engine and request scheduling

The first major change replaced fixed HF batches with vLLM continuous batching.
Each GPU still owned its complete model; tensor parallelism remained one. V22
allowed **2,048 active sequences**, **4,096 batched tokens**, and a **2,048-token
model context**, normally admitting two ligands with 1,000 requests each.

The tokenizer ran on the CPU and supplied `prompt_token_ids` directly. vLLM used
`skip_tokenizer_init=True` and `detokenize=False`; the application retained the
correct tokenizer and strict graph/code parser. It used `ignore_eos=True` with
the explicit conformer stop ID, rather than stopping on an unrelated model EOS.

For deterministic group admission, V22 paused scheduling with `sleep(level=0,
mode='keep')`, enqueued the complete request group, recorded the internal-to-external
request-ID mapping, and resumed scheduling. Weights and KV memory stayed resident.
The application collected every completion and restored the submitted order before
parsing. This prevented the engine from starting a partly admitted group while the
frontend was still enqueueing requests.

The separate async engine used `fork`; parent CUDA initialization was deferred until
after engine construction. Device identity, fork mode, precision and memory-monitor
installation were checked explicitly. An early in-process route was useful for
determinism, but was not the final V22 engine setup.

Prefix caching was **disabled** after the measured comparison. V22 did not retain
one prefilled ligand prefix across all 1,000 generations as a special persistent
optimization. Ordinary autoregressive per-request KV caching remained active.

### Coordinate decoding

The second major change decoded **256 accepted code streams together**. Decoder
plans reused GPU buffers keyed by padded graph width and captured CUDA graphs
for repeated decoder execution. Widths were padded to multiples of eight. Each
worker warmed every required width, including the largest positional cache, before
generation.

Codes were assembled in pinned CPU buffers, copied asynchronously to the GPU,
decoded, and copied back into pinned float32 buffers. Tail batches were padded
with an existing valid code stream and trimmed afterwards. One completion event
was synchronized per ligand instead of repeatedly invoking scalar decode and
transferring tiny results. Padding did not create additional Qwen attempts or
additional output conformers.

Qwen generation overlapped CPU parsing, decoder work on a dedicated CUDA stream,
and storage. A single decoder owner and bounded pending queue prevented unbounded
buffer growth. In the production wrapper, at most two pending group futures were
allowed before collection. This overlap was **within each GPU's independent
pipeline**, not cross-GPU token or coordinate copying.

Decoder tensors remained FP32. The gain did not come from int8/int4 quantization,
downcasting stored coordinates, omitting atoms, or minimizing conformers. Batch
arithmetic nevertheless introduced small numerical differences from scalar decode;
the measured tolerances are reported in Section 5.

### CPU and engine overhead

The later gains addressed CPU work that became important after generation and
decoding were faster:

- Cache the native Python package-to-distribution mapping for the immutable
  environment, build it with eight CPU workers, and verify its checksum, Python
  prefix and complete Python build string before use.
- Cache immutable import/file-stat work and use vLLM's native environment cache
  after initialization. Generated compiler files remained outside the immutable
  cache assumptions.
- Monitor device-wide free VRAM through NVML without prematurely creating a
  parent CUDA context. Disable unnecessary per-token engine statistics.
- Deliver completed sequences once from a custom final-only async scheduler,
  suppressing intermediate frontend messages while retaining native request,
  stopping, event and cache-state updates.
- Avoid recursive cloning of request-owned sampling parameters where the guarded
  shallow/skip-clone route was safe.
- Skip a full-attention KV allocation call only when an ordinary running decode
  step provably fit its already owned blocks and required no other allocation
  state change. Boundary, prefill and unsupported cases retained native behavior.
- Skip random-noise work on sampler tiles containing only masked `-inf` logits.
  Native top-k behavior, RNG/indexing and final reduction were retained.

These process-local hooks were guarded by hashes of the pinned native vLLM source
and qualified against native/repeated controls. They are not generic patches to
apply unreviewed after upgrading vLLM. The allocation shortcut and sampler retained
both exercised fast paths and native fallbacks.

For the small benchmark, avoiding NPZ compression reduced CPU work while preserving
lossless arrays. Production subsequently adopted the topology/Zarr/Parquet schema
in Section 10 instead of retaining one NPZ for every ligand.

### What was not promoted into production

There was no separate hand-applied `torch.compile` wrapper around the entire Qwen
model. The selected vLLM engine used its compilation/CUDA graph path and qualified
capture sizes; the coordinate decoder had its own explicit captures. Disabling
compilation did not win the recorded full comparison.

Later batched-request-update and resident-worker experiments were not silently
folded into V22. A later 100,000-attempt paired test suggested about a 3.3% gain,
but did not establish a full-million result. Synthetic top-k alternatives were
rejected when tie handling differed. Speculative/ngram replay estimates were not
measured end-to-end GPU speedups and were not installed. Failed or censored trials,
including the near-tail VRAM-floor failure in V15, were not accepted as completed
million-attempt timings.

### Frozen V22 settings

| Setting | Effective value |
| --- | --- |
| Qwen dtype | BF16 |
| Coordinate decoder and stored coordinate dtype | FP32 |
| TF32 and float32 matmul precision | Enabled /`high` |
| Tensor parallel size | 1 |
| Active sequences per GPU | 2,048 |
| Maximum batched tokens | 4,096 |
| Maximum model context | 2,048 tokens |
| Maximum new tokens per attempt | 1,000 tokens |
| vLLM GPU memory utilization target | 0.60 |
| Prefix caching | Disabled |
| Scheduling | Separate async engine, final-only delivery, paused group admission |
| Engine multiprocessing | `fork`, deferred parent CUDA initialization |
| Decoder chunk and capture | 256 /CUDA graphs enabled |
| Temperature /top-p /top-k | 1 /1 /50 |
| Stop token | 151672 |
| Suppressed token IDs | 151929–151935 |
| Ignore unrelated model EOS | True |
| Seed base | 20261127 |
| Metadata preparation workers | 8 |
| Device-wide minimum free VRAM | 5% |

The 60% setting is vLLM's memory allocation target, not a 60% GPU execution limit
or a cap on total device memory use. It leaves room for the decoder, captured
plans and working buffers on the same GPU. Joint decoder/engine warmup and the
device-wide 5% free-memory guard were still required.

The qualified Qwen CUDA graph capture sizes were:

```text
[1, 2, 4, 8, 16, 32, 64, 128, 256, 512, 1000, 1024, 2000, 2048]
```

Sources: [V22 handoff](../b200_v22/README.txt), pinned source
`b83a5137c8769c7d250f616da323a4f8fc3282f2`, and
`/mnt/weka/mbedrosian/outputs/b200-throughput-pilot-20261127/optimization-results/FULL_MILLION_RESULTS.csv`.

## 5 Numerical fidelity and scientific quality

V22's **471.814 s cold wall** included worker imports, model initialization,
decoder warmup, generation, parsing, decoding, output storage, and terminal
checksum/coverage verification. Adding **14.577 s** of metadata preparation gives
**486.391 s**. It excludes queue waiting, qualification gates, the separate scalar
audit and later physical-quality analysis. Its **222.171 s scalar audit** generated
no new Qwen samples. Generation plus preparation plus that audit totalled
**708.562 s**. The original V22 allocation also ran two 112,000-attempt gates;
its million-attempt timing is not the duration of all 1,224,000 newly sampled attempts.

Thus the HF speedup is **14.005×** using cold generation wall, or the more conservative
**13.585×** including preparation. Relative to the earlier 1,695.282 s vLLM/scalar
pipeline, V22 including preparation was approximately **3.485×** faster.

Every V22 saved stream was decoded again through the scalar FP32 reference. The
comparison used the **same codes**, so decoder changes were not confounded with
different samples:

| Numerical check | Observed V22 result |
| --- | ---: |
| Accepted outputs compared | 992,301 |
| Status mismatches | 0 |
| Maximum raw Cartesian component drift | 0.013947845 Å |
| Outputs exceeding 0.01 Å | 2 |
| Outputs exceeding the authorized 0.05 Å limit | 0 |
| Aligned RMSD p99 | 0.000368274 Å |
| Robust signed chiral-volume flips relative to scalar | 0 |

The preferred 0.01 Å bound was **not** met by every output. The authorized 0.05 Å
component-drift limit was met. These are decoder comparisons, not a guarantee that
generated conformers have the requested physical chirality.

V22 matched V19's one million token streams/statuses and all 992,301 accepted
coordinate arrays bitwise. Other schedule changes sometimes changed draws despite
the same seeds; for example, V19 versus V14 changed 435 token streams and two
status labels. Seed stability alone is not a promise of schedule-independent
floating-point sampling.

A separate CPU analysis scored the complete saved HF and V22 million-attempt arms:

| Quality metric | Basic HF | V22 |
| --- | ---: | ---: |
| Parser/graph accepted outputs | 992,306 | 992,301 |
| Geometry plus requested 3D stereo passing per attempt | 90.7167% | 90.7508% |
| Tetrahedral mismatch among stereo-bearing accepted outputs | 14.2523% | 14.2606% |
| Mean per-ligand symmetry-aware pair RMSD | 1.819595 Å | 1.817579 Å |

The paired ligand-bootstrap interval for the combined-quality difference was
−0.032205 to +0.1025 percentage points. This supported no meaningful aggregate
regression on the saved test, not a formal universal equivalence guarantee. Pair
diversity used 500 deterministic proposed pairs per ligand, not every possible pair.

Raw MMFF94s analysis covered 999 supported ligands per arm and found a median
ligand-level median-energy shift of +0.007397 kcal/mol. That separate analysis
added hydrogens at calculated positions for forcefield evaluation, without changing
the original heavy-atom coordinates; it did not add hydrogens to production data
or minimize it. No energy threshold filtered the delivered dataset.

The approximately 90.7% combined pilot yield is specific to the stated geometry
and coordinate-derived stereo checks. It is not full PoseBusters validity, an
energy/strain pass rate, reference-conformer coverage, or docking performance.
These full physical-quality measurements were **not extrapolated as measured
statistics for the 1.27-billion-attempt production dataset**.

Sources: [V22 specification](../b200_v22/README.txt) and
`/mnt/weka/mbedrosian/outputs/b200-throughput-pilot-20261127/full-quality-v22/FULL_QUALITY_REPORT.txt`.

## 6 Qualification before production

The first task was to stage and verify code, frozen input manifests, weights,
tokenizer, decoder, runtime and shared caches. The four-GPU reference was reproduced
before expanding production to eight independent replicas.

| Gate | Allocation or execution | Result |
| --- | --- | --- |
| Historical V22 replay | 10546, same four physical B200s | All 1M tokens/statuses and all 992,301 accepted coordinate arrays identical |
| Tiered production wrapper | 10554, 896 structures /30,400 attempts | 30,281 accepted, 119 failures; storage joins passed |
| Repeated tier output comparison | 10549 versus 10554 | All 30,400 seeds, tokens, statuses and coordinate bytes identical |
| Receipt-based restart after reclaim | 10559, all four tier jobs | All 16 workers skipped completed work; zero new generations |
| Largest-molecule and fs2 path | 10563, 8 structures /8,000 attempts | 7,652 accepted; transfer, receipts and source reclaim passed |
| Largest-job decoder warmup | 10565, 7,404 structures on ranks 0–3 | Actual decoder widths preflighted; zero new generations |
| Complete-index topology preflight | Eight CPU workers | All 1,763,929 inputs passed in 570.443 s |

The matched Slurm generation-step times were **466.419 s original versus 468.424 s
replay**, about 0.43% slower. These scopes must not be mixed with the larger
486.391 s reference that includes controller work and metadata preparation.

The tier panels exercised group sizes 200, 20, 2 and 2 for budgets 10, 100, 800 and
1,000. Their minimum free VRAM ranged from 24.53% to 36.53%; the extreme-size panel
reached 10.02%, above the 5% guard. The complete index required a maximum padded
decoder width of 144 and at most 18 widths per worker. The CPU width inventory
did not replace each worker's actual GPU warmup and device-memory checks.

Qualification caught and fixed standard Zarr edge-chunk padding, chunk indices
10 and above, all-null Parquet type inference, omitted topology bytes in shard
estimation, and incorrect cache placement. Topology-only SDF drawings also required
deterministic fallbacks: full-index checking exposed 219 stereo/layout edge cases,
all resolved without changing the input graph or generated 3D coordinates.

Sources: [qualification and production timeline](../final_qwen_generation_validation_20261130.md)
and `/mnt/weka/mbedrosian/firebird-artifacts/casf-chembl34-final-qualification/`.
These qualification outputs are not canonical production attempts.

## 7 Production decomposition and execution

The campaign planner materialized **66 immutable gzip CSV job manifests**, plus
`campaign.json`, totalling about 67 MB. Each job had one budget tier and at most
20 million attempts. Ligands were sorted by input atom count, then SMILES length
and ID, and assigned round-robin to eight fixed worker ranks before slicing rank
work into jobs. This distributed similarly sized work across replicas and made
each rank's local groups size-coherent. It was not an online adaptive work-stealing
scheduler and did not change budgets according to observed success.

The scientific work unit was a complete ligand budget. No billion-row attempt
manifest was materialized in advance. Job 0 had 2,438,850 attempts; job 65 had
14,806,000. Jobs 0 /1–2 /3–13 /14–65 corresponded to budgets 10 /100 /800 /1,000.

Production retained V22's request window by changing the number of ligands grouped:

| Budget per ligand | Ligands per group | Requests per group |
| ---: | ---: | ---: |
| 10 | 200 | 2,000 |
| 100 | 20 | 2,000 |
| 800 | 2 | 1,600 |
| 1,000 | 2 | 2,000 |

The 200- and 20-ligand groups were qualified production extensions, not part of the
original V22 million-attempt experiment. The final recovery tail used one ligand
per group as described in Section 9.

Each Slurm allocation requested one exclusive node, **8 B200s, 8 tasks, 16 CPU cores
per task, 1,400G host memory, and a four-hour time limit**. `srun` bound one visible
GPU to each task with CPU core binding and `--kill-on-bad-exit=1`. The launcher
requested a USR1 signal 15 minutes before the limit, used `--no-requeue`, and
implemented explicit receipt-aware retries. Each GPU loaded a full model and
decoder: there was no tensor parallelism, distributed model sharding, or required
inter-GPU coordinate transfer.

The original native production checkout stayed clean at
`64c7a1e4bb0bc4071349e239d8ed4aa0559e1677`. Its workers imported generation code
exported from exact V22 commit `b83a5137c8769c7d250f616da323a4f8fc3282f2`, rather than
whatever throughput code happened to be at branch HEAD. `run_manifest.json`
recorded wrapper, deployment, config, campaign, input and model identities.

Runtime precedence matters: the V22 resolved snapshot retains historical benchmark
fields such as `world_size=4`, `attempts_per_ligand=1000`, a one-hour allocation field
and `storage_floor_bytes=0`. The production worker obtains **world size and storage
guards from deployment YAML, per-ligand budgets from frozen job files, and resource
limits from the Slurm launcher**. Those historical fields do not mean production
used four GPUs, gave every molecule 1,000 attempts, or disabled disk safety.

Job 0 was submitted first as **10576_0**. After its generation and durable-output
checks passed, jobs 1–65 were submitted as **10615**, initially `1-65%1`. The
intended policy was one eight-GPU allocation at a time. Later external throttle
changes produced overlap; the operator did not treat that as authority for further
resource expansion. The final accounting includes the actual overlap rather than
assuming the launch policy remained unchanged.

The effective generation environment was Python 3.12.3, vLLM 0.34.0, Torch
2.14.0 with CUDA 13.0, Transformers 5.22.0, tokenizers 0.23.3, NumPy 2.3.5,
RDKit 2026.9.2, PyArrow 26.0.1, CUDA toolkit 13.0.88, GCC 13.3 and driver
580.178.04. Observed B200 memory was 183,359 MiB. The project pinned the full
Python build and native source files, not just package version labels.

Deterministic per-attempt seed derivation was:

```python
key = f"{20261127}:{ligand_id}:{attempt_id}".encode()
seed = int.from_bytes(hashlib.sha256(key).digest()[:4], "little") & 0x7fffffff
```

Attempt IDs start at zero within each ligand. Changing rank placement or request
grouping can still change numerical sampling behavior despite stable seed identities.

Sources: [worker](../../scripts/b200_final_generation/worker.py),
[launcher](../../scripts/b200_final_generation/final_generation_8xb200.sbatch),
[deployment YAML](../../deployment/final_generation/qwen_v22_8xb200.yaml), archived
`provenance/runtime/resolved-production.json`, and `generated_dataset/run_manifest.json`.

## 8 Estimates compared with actual execution

The planning calculation used the conservative V22 benchmark of 486.390631 s per
million attempts on four GPUs and assumed linear scaling to eight:

```text
planned attempts = 1,272,210,150
ideal eight-GPU hours = attempts / 1,000,000 × 486.390631 / 2 / 3,600
                     = 85.943208 hours = 3.580967 days
ideal allocated GPU-hours = 85.943208 × 8 = 687.545664
```

Allowing for queueing, 66 startups, offload and backpressure, the operational estimate
was **4–6 elapsed days**. The storage estimate was **0.55–0.85 TB**, with a recommended
1 TB durable-destination reserve. Its coordinate-only estimate was about **461.7 GB**,
using 30.48 budget-weighted input atoms and the pilot's 99.2301% acceptance.

| Quantity | Planning expectation | Actual recorded result |
| --- | --- | --- |
| Canonical attempts | 1,272,210,150 | 1,272,210,150 |
| Eight-GPU ideal wall | 85.94 h | Not a strictly eight-GPU wall experiment |
| Operational elapsed generation | 4–6 days | 57.99 h /2.42 days |
| Allocated B200 GPU-hours | 687.55 under ideal scaling | 519.48 including production recovery |
| Maximum GPUs at once | Intended 8 | Observed 16 |
| Canonical shard payload | 550–850 GB | 480.64 GB |
| Raw coordinate values before chunk padding | About 461.7 GB | 460.56 GB |

The first production allocation started **2026-11-30 22:14:53** and the last ended
**2026-12-03 08:14:13**. There were 28,597 seconds with 16 GPUs allocated,
176,573 seconds with eight, and 3,590 seconds with no production allocation.
The integrated allocation cost corresponds to **64.935 hours at eight GPUs**, but
that is a resource-normalized accounting quantity, not an observed serial replay.

The production workload differed from the uniformly 1,000-attempt random pilot:
it had tiered budgets, size-coherent groups, different molecule sizes, a different
storage writer and transfer backpressure. The observed lower GPU-hour cost than the
pilot extrapolation therefore does not isolate a new inference-engine speedup.
The raw-coordinate estimate was close; the total hybrid-storage estimate was
conservative. Quoting 57.99 versus 85.94 hours alone would confound resource overlap
with workload and pipeline differences.

Allocation accounting covered **73 main allocations**, without double-counting
their `.batch` or `.0` child steps:

| Allocation role | Allocated B200 GPU-hours |
| --- | ---: |
| 66 eventual successful allocations | 508.215556 |
| Four rejected Python-build startups | 0.308889 |
| Original partially successful job 65 | 9.800000 |
| Rejected recovery qualification setup | 0.442222 |
| Failed recovery native-control memory qualification | 0.715556 |
| Total | 519.482222 |

The 9.8 GPU-hours from original job 65 were not all wasted: that allocation produced
the preserved 9,552-ligand prefix. The final successful allocation also included
native-versus-fixed qualification. Earlier optimization and prelaunch qualification
jobs are outside these 519.48 GPU-hours; this is not the complete research-project
compute bill or active GPU-kernel time.

Sources: [original estimate](../final_qwen_generation_runbook.md), final
`provenance/slurm_allocation_accounting.json`, `provenance/slurm_resource_timeline.json`
and their archived calculation scripts.

## 9 Failures and recovery during production

### Storage and transfer incidents

The original source-space snapshot was approximately 80 GB free on fs1 and 40 GB
on fs2. Neither was large enough for the full dataset. Shards were therefore written
in bounded pieces and continuously pulled back to YSU over SSH. Destination space
was shared, not reserved; the initially recommended full-run reserve was not yet
available when the authorized campaign started.

The transfer path initially used four parallel streams. Read-only probes suggested
16 might help, but a real production burst at that cap encountered SSH resets.
The loop was reduced to **eight streams**, retaining a **64,000,000,000-byte destination
floor**. A subsequent 19-shard production pass transferred 7,444,915,027 bytes in
491.122 s, about 14.46 MiB/s including validation and acknowledgments. This measured
pass is not a guaranteed sustained link capacity.

A destination ENOSPC interval on 2 December paused offload while retaining source
payloads and incomplete transfers. Two full-size corrupted partial chunks could
not be repaired with append mode; the receiver gained one guarded retry using
`--checksum` without append, then revalidated the entire shard before publication.
No corrupt shard was published as canonical, and no GPU regeneration was needed
for that transfer repair.

External array concurrency changes also exposed source-reclaimer races: independent
allocations could validate/delete the same already-receipted source copy. Affected
destination payloads passed full checksums and reader audits. Later reclaimer
sweeps were stopped and source copies retained for one serialized final cleanup.
Missing eager-watcher snapshots were separately fixed by rescanning after worker
completion; they were not treated as evidence that molecular data had vanished.

### Python build drift

Compute-node `/usr/bin/python3.12` changed from the qualified August 31 build to a
November 25 build, although both reported Python 3.12.3. The unchanged package-cache
guard detected the full build-string mismatch before Qwen sampling. Original jobs
39–42 failed at startup with zero generation attempts.

The retained qualified interpreter was copied into project storage, verified, and
the project venv's Python symlink repointed to it. The system Python and installed
packages were not modified; the old symlink was preserved. The pinned binary is:

```text
/mnt/fs2/casf-chembl34/final-generation/interpreter/cpython-3.12.3-e50d468e8b0adfb0/python3.12
SHA256 e50d468e8b0adfb05733f5b87b3cff34829c4a8c1aea50c865aa8bdfe4bb150f
```

After CPU-only compute-node validation, job 39 ran as `11661_39` and jobs 40–42
as `11662_40`–`11662_42`. Held later original tasks resumed only after the recovery
sequence passed. The cache was not silently rebuilt to bypass an immutable-run guard.

### Partial job 65 and the qualified scheduler fix

Original job **10615_65** failed after 4,410 seconds with
`RuntimeError: Unexpected stale output in non-resumable pilot`. This was not the
original job failing an OOM check. Native asynchronous KV-cache preemption can
legitimately produce a stale output for a non-resumable request. The custom final-only
scheduler incorrectly rejected that native case; downstream engine-dead messages
were consequences of that failure.

Eight already sealed shards contained **9,552 structures /9,552,000 attempts** and
were retained. The remaining **5,254 structures /5,254,000 canonical attempts**
required recovery. Some unsealed in-memory work was lost; at least 1,368 additional
ligands had been logged as processed but not durably sealed, with further in-flight
work not fully counted. Such discarded execution is overhead, not extra published
attempts or grounds to duplicate the preserved prefix.

Patch `0e7061b630e0a997630d1d0105cef4ce684d90b7` removed the incorrect stale-output
rejection and forwarded `is_stale` unchanged to the native helper. It did not reset
native counters or invent a different stopping rule. The original staged runtime
and clean production checkout stayed intact; a separately recorded overlay supplied
the corrected scheduler for the recovery.

Two recovery qualification allocations failed before the final successful retry:

- **11704_65** rejected the qualification probe's class name before model admission:
  zero new Qwen attempts. The harness was corrected to preserve the literal V22
  constructor import contract while recording the actual probe binding.
- **11705_65** crossed the 5% free-VRAM guard during the native-control two-ligand
  burst. Four saved control ligands /4,000 attempts survived; this was not a completed
  16,000-attempt control. The fixed phase and canonical resume did not run.

The recovery then limited admission to **one 1,000-attempt ligand per group**, leaving
the actual budget, seed derivation, sampler, precision and decoder unchanged. Full
remaining-topology decoder warmup and generation/decode overlap remained enabled.
CPU tests exercised native and corrected stale intermediate/stopping branches and
token trimming. They were targeted helper tests, not a complete GPU scheduler replay.

Successful allocation **11716_65** ran sequentially after job 64, on eight B200s:

| Step | UTC interval on 3 December | Wall seconds |
| --- | --- | ---: |
| Native one-ligand qualification | 07:17:44–07:23:34 | 350 |
| Corrected scheduler qualification | 07:23:34–07:29:10 | 336 |
| Canonical unsaved-tail generation | 07:29:12–08:14:13 | 2,701 |

Each qualification mode generated 16 selected heavy ligands ×1,000 attempts, or
32,000 noncanonical attempts across both modes. All 16,000 paired tokens, seeds
and statuses matched; all **10,933 accepted coordinate arrays** matched bitwise.
Minimum free VRAM was about 22.44% in both modes. No naturally stale GPU event
occurred in that smaller grouping; the targeted CPU tests covered the corrected
branch. This was not a new full-million bitwise V22 replay.

The final job-65 union contained 14,806 structures /14,806,000 attempts, with
13,448,710 accepted geometries and 1,357,290 failures across 16 shards. The final
5,254 structures therefore have an explicit runtime variant, not a claim of pristine
unpatched V22. `SCHEDULER_RECOVERY.json` and the recovery manifests identify the
actual module hashes and grouping. Saved-prefix and resumed-tail shards were
reconciled exactly once in the final audits.

Sources: [chronological failure and recovery evidence](../final_qwen_generation_validation_20261130.md),
[scheduler patch](../../scripts/b200_throughput/final_only_scheduler.py),
[recovery entrypoint](../../scripts/b200_final_generation/preemption_recovery.py), and
`recovery-job0065-20261203/` in the final run. The successful recovery entrypoint
commit was `9ecf5c562c2551cc65f51c1de2173f702d7d8d24`.

## 10 Storage schema and durable offload

The canonical output is a hybrid molecular dataset, **not one SDF per conformer**
and not an SDF containing a billion duplicated connection tables:

```text
generated_dataset/
  run_manifest.json
  shards/
    shard_jNNNN_rNN_NNNNN/
      shard.json
      checksums.sha256
      production_layout.json
      topologies.sdf
      coordinates.zarr/
      attempts.parquet
      ensembles.parquet
      failures.parquet
      token_streams/
        token_ids.npz
        index.parquet
```

`topologies.sdf` contains each ligand graph once per shard. It preserves atom order,
elements, bond endpoints/orders, charges, isotopes and input stereochemistry, together
with `LIGAND_ID`, `CANONICAL_ISOMERIC_SMILES`, `GENERATOR`, `ATOM_ORDER` and
`COORDINATE_ROLE`. Aromatic systems use the SDF/Kekule representation from which
RDKit recovers aromaticity. Any coordinates in this SDF are **topology-only 2D
depictions**, not generated 3D output. Drawing fallbacks and round-trip checks never
operated on the generated coordinate arrays.

`coordinates.zarr` is a standard **Zarr v2** array with shape `(atom_rows, 3)`, dtype
little-endian float32 (`<f4`), C order, chunks `(65536, 3)`, no compressor or filters,
and units angstroms. Edge chunks are physically padded to the standard chunk shape;
logical array shape defines the meaningful rows. This stores the decoded model
output without further coordinate quantization, alignment, hydrogen placement or
relaxation.

`attempts.parquet` is authoritative. Its schema is:

| Column | Arrow type | Meaning |
| --- | --- | --- |
| `ligand_id` | string | Supplied `ch34_...` identity |
| `generator` | string | Generator identity |
| `attempt_id` | uint16 | Zero-based attempt within ligand |
| `seed` | int64 | SHA-derived sampling seed |
| `status`, `failure_category` | string | Terminal success or failure |
| `expected_atom_count` | int32 | Topology atom count, including supplied explicit H |
| `coordinate_offset` | int64 | First coordinate row within this shard, or null |
| `coordinate_count` | int32 | Coordinate atom rows, or null on failure |
| `strict_rotatable_bonds`, `generation_budget`, `job_id` | int32 | Frozen assignment |
| `worker_rank` | int16 | Replica ownership |

A successful row has `status == 'success'`; its geometry is exactly
`coordinates[offset:offset + count, :]`. A failed attempt has null offset/count.
The offset is **shard-local**, not a global row number or `attempt_id × atom_count`.

`ensembles.parquet` records each ligand's scheduled, valid and invalid counts and
coordinate range, plus budget and execution metadata. A zero-accepted ligand has
`coordinate_start = null` and zero coordinate rows. `failures.parquet` records all
terminal failed attempts. Every failed raw token stream is retained; successful
streams use a deterministic 1-in-10,000 audit sample. Consequently, the delivered
dataset can reconstruct every accepted geometry, but does not retain every successful
token stream for a complete future neural-decoder replay.

Shards target **1,000,000,000 bytes**, with an actual on-disk maximum of
**1,500,000,000 bytes**. A ligand's complete attempt budget is not split between
shards. A `.partial` shard becomes visible only after payload writing, checksums,
validation and atomic sealing. Unsealed partials are never completion evidence or
eligible for transfer. The 896 shard directories contain multiple files, including
Zarr chunks; **896 shards does not mean 896 filesystem files**.

The preferred spool was fs1; fs2 was fallback. Write admission required 20 GB/18 GB
free-space floors plus a 12 GB concurrent-writer reserve, giving effective 32 GB
and 30 GB thresholds. With the original 80/40 GB free snapshot, the safe transient
window was about 58 GB rather than 120 GB. Workers polled every 30 s, waited up to
15 min for space, then exited safely for receipt-aware recovery if necessary.

YSU polled both spools every minute, copied sealed shards with rsync and lossless
zstd wire compression, validated complete payload checksums, and atomically published
the destination. It returned a receipt before source reclaim was permitted. The
receipt binds run ID, shard ID, metadata/checksum hashes and complete ligand
inventory. Restart consults sealed local shards and returned receipts, so a source
copy already deleted after verified transfer is still recognized as complete.
Wire compression did not change the uncompressed on-disk float32 representation.

Sources: [storage implementation](../../src/casf_benchmark/final_generation/storage.py),
[transfer implementation](../../src/casf_benchmark/final_generation/transfer.py),
[offload launcher](../../deployment/final_generation/ysu_pull_loop.sh), and each shard's
`production_layout.json` and `checksums.sha256`.

## 11 Final output and verification

| Strict rotatable bonds | Attempt budget | Accepted geometries | Terminal failures | Structures with zero accepted |
| --- | ---: | ---: | ---: | ---: |
| 0–2 | 10 | 2,416,491 | 22,359 | 305 |
| 3 | 100 | 21,739,326 | 149,974 | 88 |
| 4 | 800 | 211,554,269 | 1,521,731 | 43 |
| 5+ | 1,000 | 1,024,999,655 | 9,806,345 | 209 |
| Total | — | 1,260,709,741 | 11,500,409 | 645 |

The accepted fraction is **99.0960291%** of canonical attempts. Failure categories
are **10,866,597 graph mismatches**, **633,738 parse errors**, and **74 missing
conformer-span outputs**. Exactly **1,763,284 structures** have at least one accepted
geometry. Failed attempts were not topped up, and the 645 zero-accepted structures
were not silently dropped.

The coordinate store contains **38,379,710,447 logical atom rows**, representing
**460,556,525,364 raw float32 coordinate bytes** before chunk padding. All canonical
shard payloads together occupy **480,641,874,530 bytes**, or **480.64 GB /447.63 GiB**.
Input mirrors, receipts, logs, recovery qualification and other operational evidence
are outside that shard-payload total.

Two final audits ran **without a `--jobs` selection**, covering all 66 logical jobs:

1. The completion audit passed at **2026-12-03 08:23:32**, requiring every frozen
   ligand once, correct tier/budget/job/rank assignment, exact terminal counts and
   verified receipts for every expected shard.
2. The standard-reader coordinate audit passed at **09:35:00**, using Zarr 3.2.1.
   It verified every payload checksum, read all float32 coordinate rows, checked
   finiteness, and validated every one of the **1,272,210,150 attempt joins**:
   atom counts, ordering, offsets, contiguous ranges, success/failure null masks
   and ensemble summaries. It processed bounded shards rather than loading the
   whole dataset into RAM.

These are complete storage/coverage checks, **not** billion-scale physical-quality,
3D chirality, energy, uniqueness or reference-coverage analyses. Numerical scalar
decoder auditing and physical-quality comparison were performed on the pilot as
described earlier, not on all production geometries.

Final statistics were reconciled against 528 winning rank reports, the job-65
prefix/tail union, all ensemble rows and failure tables. The owned offload loop then
exited cleanly. A final serialized native sweep removed the remaining **40 verified
source copies /29,595,810,989 bytes**, leaving all YSU payloads intact. Final state
had **896 returned receipts and 896 reclaim tombstones**, no retained source shards
or run-spool partials, and no owned campaign allocations left. Model weights,
environments, caches, logs and control evidence were retained.

The completion receipt was published at **09:48:49** after audits, reconciliation
and cleanup. Owned monitoring/offload processes were stopped; the completed campaign
must not be resubmitted to “finish” the 645 zero-accepted structures.

The recorded final tests passed all **87 relevant tests**. The full repository run
reported **546 passed, 1 skipped, 2 failed**; the failures were the pre-existing
missing dashboard SQLite asset and resulting absent dashboard tables, not generation
logic failures. These are historical final-run results, not a claim that this report
reran the full data audit or all GPU qualifications.

During report preparation, the same 87 focused tests were rerun and passed in
2.84 seconds on the YSU Python 3.13.12 test environment. The eight proof hashes
listed below, historical Git identities, relative source links and headline count
arithmetic were also checked. The native generation environment remained Python
3.12.3; passing CPU tests on YSU does not substitute for the recorded B200 gates.

## 12 Reading and reconstructing the raw output

This bounded example reads an accepted attempt from one shard and combines its
coordinate slice with the stored topology. It does not mutate canonical data or
call `AddHs`, optimize, align, or reassess stereo labels from the coordinates.

```python
from pathlib import Path

import pyarrow.parquet as pq
from rdkit import Chem
import zarr

shard = Path(
    "/mnt/weka/mbedrosian/firebird-artifacts/casf-chembl34-final/"
    "chembl34-qwen-v22-v4-final/generated_dataset/shards/"
    "shard_j0000_r00_00000"
)
Chem.SetUseLegacyStereoPerception(False)
attempt = pq.read_table(
    shard / "attempts.parquet", filters=[("status", "=", "success")]
).slice(0, 1).to_pylist()[0]

mol = next(
    m for m in Chem.SDMolSupplier(str(shard / "topologies.sdf"), removeHs=False)
    if m is not None and m.GetProp("LIGAND_ID") == attempt["ligand_id"]
)
coords = zarr.open_array(str(shard / "coordinates.zarr"), mode="r")
offset, count = attempt["coordinate_offset"], attempt["coordinate_count"]
xyz = coords[offset:offset + count, :]
assert count == mol.GetNumAtoms() and xyz.shape == (count, 3)

conformer = Chem.Conformer(count)
conformer.Set3D(True)
for atom_id, (x, y, z) in enumerate(xyz):
    conformer.SetAtomPosition(atom_id, (float(x), float(y), float(z)))
mol.RemoveAllConformers()  # Discard only the in-memory topology depiction.
mol.AddConformer(conformer, assignId=True)
mol.SetProp("ATTEMPT_ID", str(attempt["attempt_id"]))
mol.SetProp("GENERATOR", attempt["generator"])
mol.SetProp("SEED", str(attempt["seed"]))
```

The reconstruction path was checked read-only on this shard for
`ch34_070d85ddd27b46d448b44225`, attempt 0, yielding five float32 atom rows and one
3D conformer. For bulk work, stream Parquet row groups and cache topology lookups
within one bounded shard. Conventional SDF export can be a separate derived view;
the canonical float32 arrays remain the reference for exact coordinates.

## 13 Reproducing the workflow

### Preserve the distinct source identities

| Role | Exact Git identity |
| --- | --- |
| Qualified V22 generation implementation | `b83a5137c8769c7d250f616da323a4f8fc3282f2` |
| Frozen original production wrapper checkout | `64c7a1e4bb0bc4071349e239d8ed4aa0559e1677` |
| Recovery stale-output patch | `0e7061b630e0a997630d1d0105cef4ce684d90b7` |
| Successful recovery entrypoint | `9ecf5c562c2551cc65f51c1de2173f702d7d8d24` |
| Final evidence and closed-state documentation before this report | `14b53f12a8772869fb15813b207f1e874f7f98c9` |

The branch is `codex/final-generation` in `YerevaNN/casf-benchmark`. Fetch complete
history: bootstrap exports V22 with `git show` and cannot reproduce it from an
unrelated shallow tree. Do not substitute branch HEAD for any historical identity.
Use a separate checkout and new run ID for a reproduction; preserve the finished
canonical run and its immutable manifest.

### Stage and qualify before submitting a new campaign

1. Verify the supplied index and immutable 67-file campaign. The archive under
   `provenance/campaign/` is the exact work decomposition used by both full audits.
   If deliberately rematerializing it, use the pinned RDKit and all index guards
   in the [runbook](../final_qwen_generation_runbook.md), then compare hashes.
2. Stage the exact Qwen weights, tokenizer metadata, bound decoder and external
   Molgen runtime. Keep model files, compiler caches and temporary directories on
   project storage, not the account home or a small system partition.
3. Reuse the qualified environment for a historical replay, including the private
   August-build interpreter. For a new installation, `envs/qwen-final/uv.lock`
   and `uv sync --frozen` provide the package lock with uv 0.11.3. A new interpreter
   or machine still needs environment-cache rebuilding and fresh qualification;
   package installation alone does not establish bitwise reproduction.
4. Run `scripts/b200_final_generation/bootstrap_firebird.sh` with the intended
   `CASF_REPO_ROOT`, `CASF_QWEN_PYTHON`, model and decoder locations. It exports the
   pinned V22 files, checks hashes and versions, and prepares the resolved runtime.
   Preserve `stage_manifest.json`, package-cache identity and staging receipt.
5. Run `preflight.py` on the **compute node**, not just its controller. Check actual
   visible GPUs, CPU binding, free memory, all decoder widths, cache/toolchain
   paths, model/decoder bindings and source manifest.
6. Repeat the four-GPU 1,000-ligand historical workload, compare every saved token,
   seed, status and accepted coordinate array, and run the tier, explicit-H,
   topology, storage, largest-input and receipt-resume gates. Keep qualification
   output separate from canonical generation.
7. Start exactly one destination offload loop for the new run ID before generation.
   Verify sustainable transport and destination headroom; use the qualified live
   overrides of eight transfer streams and a 64 GB receiver floor when appropriate.
   The shell script defaults are more conservative and are not the historical
   live override values.
8. Submit one small logical job, audit its complete durable output, then submit the
   rest as an array with `%1`. A retry array has its own throttle: serialize retries
   against other active arrays. Intentional multi-allocation concurrency requires
   first implementing and qualifying shared source-reclaimer serialization.
9. Monitor rank progress, allocation states, stderr, VRAM minima, source/destination
   space, transfer backlog, receipt counts and terminal failure classes. Preserve
   genuine allocation failures in accounting. Resume from receipts and sealed
   ligands, not from a log line saying an unsealed ligand was processed.
10. After the final transfer, require **both unrestricted audits**, exact statistics,
    receipt reconciliation and serialized source cleanup before publishing a new
    campaign completion receipt. Do not top up scientific failures to make counts
    of accepted geometries equal the planned attempt budget.

The [operational runbook](../final_qwen_generation_runbook.md) retains the exact staging,
submission and audit commands. It labels historical run IDs so they are not mistaken
for instructions to rerun the completed data. For this completed run, the audit
commands had the following shape; rerunning them reads the full dataset and is
substantial I/O work, not necessary to use the saved proofs:

```bash
PYTHONPATH=src python -m casf_benchmark.final_generation.audit \
  --campaign-root RUN_ROOT/provenance/campaign \
  --destination-root /mnt/weka/mbedrosian/firebird-artifacts/casf-chembl34-final \
  --run-id chembl34-qwen-v22-v4-final --output NEW_COVERAGE_REPORT.json

PYTHONPATH=src python -m casf_benchmark.final_generation.coordinate_audit \
  --campaign-root RUN_ROOT/provenance/campaign \
  --destination-root /mnt/weka/mbedrosian/firebird-artifacts/casf-chembl34-final \
  --run-id chembl34-qwen-v22-v4-final --output NEW_COORDINATE_REPORT.json
```

`RUN_ROOT` above denotes the absolute final run directory, not a literal shell
variable. Use a new report path rather than overwriting registered evidence.
Omitting `--jobs` is essential for campaign-wide proofs.

### Evidence needed to verify this result

All paths in this table are relative to the final run root. These files were already
produced during close-out; writing this report did not change canonical data or
the registered proof files.

| Evidence | SHA256 |
| --- | --- |
| `CAMPAIGN_COMPLETE.json` | `1c20af1de8c7b0fb7fe5be340437e4638ed38e8535e35106c0fa9c202d7ce209` |
| `completion_audit.json` | `92c04d65bc72c54f568014fae46109eadfba87b46576c481cc1f3f77802f45a2` |
| `coordinate_audit.json` | `fffa4fc8d4e04f8226d2e052a70cef91e5012ce597d2638cfb5736b6d9702a89` |
| `final_dataset_statistics.json` | `10954f1388df03663afeea97d66a92909a07bf0369cf37692030c80211657a45` |
| `provenance/final_evidence_manifest.json` | `d853de9b2a4b5a9a905f277430c90c2b7d3363a4a46943135758392e097adde7` |
| `provenance/campaign/campaign.json` | `abdd7f7e039db0896a474090c7f42e57b75c87184754c7a20cd1f4cb3fb90630` |
| `provenance/runtime/resolved-production.json` | `139c69bafa77805f0e17f45a40e76baacf70a7fc712edd602e631b0de57fbad3` |
| `generated_dataset/run_manifest.json` | `1eba1e47c3264965ebffb9779a0c46de4036e6ef45609d27003b1e31a99afb9e` |

The final evidence manifest pins 36 core proof files. Additional exact inventories
cover 71 mirrored input/config files, 35 frozen runtime files, nine external runtime
source files, 13 tokenizer/model metadata files, and 146 production stdout/stderr
logs from the 73 allocations. Some inventories cover overlapping roles; their counts
should not be summed as unique dataset files. The input mirror is Qwen-only; its
copied README/checksum manifest may name master-index files not copied into it.

Per-shard manifests, checksums and all 896 verified receipts protect the canonical
payloads. Recovery records preserve failed qualification attempts, actual scheduler
module hashes, the original prefix and resumed-tail union. Accounting scripts retain
main-allocation selection and overlap integration, so allocated GPU-hours can be
recomputed without treating every child step as another allocation.

The delivered result is therefore a complete, auditable **raw model-output ensemble
dataset for the supplied index and attempt policy**. It is not a minimized library,
a unique-conformer catalogue, or a guarantee of physically correct geometry. Those
distinctions are central to its intended use in studying unminimized conformer data.
