# Sampling budgets on PDBbind ref

This directory contains the compact evidence for the flexibility-adaptive
benchmark budgets reported after the PLINDER-22 allocation experiment. The
calculation uses the 1,044 selected PDBbind ref ligands, the paper's primary Qwen
1.7B FSQ step-41,054 pools, and the existing LoQI pools.

The analysis was run from `YerevaNN/casf-benchmark` revision
`900b5a9f5610ee4f0aef8c1a97428a870441fa76` with RDKit 2026.03.5:

```bash
python scripts/analyze_casf_saturation_source_policies.py \
  --qwen-root /mnt/weka/mbedrosian/pharma_generation_analysis/v2_1p7b_coordtoken_step41054/casf_benchmark_runs/qwen_1p7b_v2_coordtoken_step41054_ref/generation/qwen_1p7b_v2_coordtoken_step41054_fixed \
  --output-dir <output-directory> \
  --workers 48
```

`metadata.json` records the source roots, manifest, seed, tested budgets, state
threshold, look-ahead size, population targets, and policy capacities. The compact
tables retain the policy-by-budget summaries, exact-count stopping rules, workload
calculation, state yield at the common 900-slot budget, and per-ligand ratio summaries.
`per-ligand.csv` retains the complete ligand-by-policy-by-budget measurements used to
derive them.

## Reported result

The central rule defines a new state at 0.75 Å and selects the smallest tested budget
for which at least 75% of ligands add no more than five states in the next 100 attempted
slots, with that condition sustained at all larger tested budgets. For the 90:10 mixture,
the resulting benchmark tiers are 10 slots for zero to two strict rotatable bonds,
90 for three, 700 for four, and a 1,000-slot cap for five or more. Across the ref
composition this is 496,230 slots, 52.46839080459771% fewer than assigning 1,000 to
every ligand. The [production schedule](../../tables/production-accounting.tex)
used 11, 110, 880 and 1,100 attempts for the corresponding groups.

At 900 attempted slots, the median 90:10-to-Qwen state-count ratio is 1.0, with an
interquartile range of 0.9538870703764321 to 1.0. The median LoQI-to-Qwen ratio is
0.41264927023440956. These values support the distinction between diminishing novelty
and total geometric-state yield.

The heuristic measures saturation of the evaluated generator-accessible geometry, not
all physical conformational space. Rejected-output positions are imputed reproducibly,
and the state count depends on one declared stream order. The 1,000-slot value for the
most flexible group caps the benchmark budget. Generation
time is not inferred from attempted-slot counts.
