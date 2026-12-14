# Generation and evaluation records for the current paper

These are companion repository records, not additional manuscript sections.
The paper specifies the scientific protocol and cites CoordToken for the FSQ
method. Execution details, machine-readable measurements, and packaging follow-up
belong here. This index describes the current study and does not require a new
training-data audit. Completed production structural validation is archived in
[production-validation](../../results-data/production-validation/).

## Generation records found

| Scope | Available records | What they establish |
| --- | --- | --- |
| Four Qwen v2 benchmark models | [Generation metadata](../../results-data/qwen-size-representation/generation-metadata.json), [training configurations](../../results-data/qwen-size-representation/training-configurations.json), [tokenizer binding](../training-audit/fsq-encoding-manifest.json) | Exact run labels and model paths, decoder hash, temperature 1, top-p 1, 1,000 requested samples, core/PLINDER seed 42 and ref shard seeds 42–45. These metadata do not record every inherited library default. |
| LoQI, Torsional Diffusion, MCF, NExT-Mol on core/ref | Eight compressed `*-manifest.tsv.gz` files in this directory; [source paths and hashes](sources.json) | Molecular identity, target, candidate and retained counts, processing flags, PB counts and failure summaries, runtime, output SDF paths. Restricted to the paper's 94 core and 1,044 ref entries. All 9,104 generator–entry–target retained counts agree with the paper's archived per-entry data. |
| Classical PLINDER baselines | [Independent torsion records](../../plinder22-data/independent-torsion/README.md), [RDKit/minimization records](../../plinder22-data/minimized-runs/README.md) | Executed baseline procedure, available seeds and rejection counts, output identity and scored results. |
| FlowR | [Adapter and launcher locations](../generator-sources.md), [evaluated pipeline description](../../tables/generation-methods.tex) | The evaluated pipeline includes force-field cleanup and stereochemical processing. Current launchers are available, but a complete executed configuration and local checkpoint lineage are not established by these documents. Do not substitute the separate unprocessed experiment for the paper's pools. |
| ChEMBL34 production | [Production records](../../results-data/generation-production/README.md), [Qwen implementation](../../results-data/generation-production/qwen_technical_appendix.md), [LoQI implementation](../../results-data/generation-production/loqi_technical_appendix.md) | Model/configuration and source identities, sampling and seed procedures, batching/environment details, saved-output totals and GPU allocation accounting. These are production settings, not evidence of the settings used for benchmark pools. |

The eight newly archived manifests contain three rows per molecule: fixed-target,
ChEMBL-count-target, and stored-reference records. The reference rows are retained
as recorded; generated-method comparisons alone contribute to the 9,104 checks.
`sources.json` preserves the complete source-file hashes and the exact extracted
scope. The files contain original output paths; those paths are provenance, not
portable public download links. No coordinates or scores were regenerated.

## Evaluation records already archived

| Result | Current manuscript records |
| --- | --- |
| Diversity, recovery, and matched budgets | [Table data and renderer](../../results-data/three-dataset-tables/), [core per-entry measurements](../../figure-data/candidates/core-entries.csv), [ref per-entry measurements](../../results-data/ref-panel/per-entry.csv), [ref selection](../../results-data/ref-panel/selection.csv) |
| PLINDER recall, precision, matching distances, and validity | [Per-molecule records](../../plinder22-data/per-molecule.csv), [current torsion records](../../plinder22-data/independent-torsion/), [primary Qwen records](../../results-data/qwen-v2/), and their cached nearest-distance arrays |
| Energy and sampling curves | [Core/ref protocol](../../results-data/core-ref-protocol/), [primary Qwen calculations](../../results-data/qwen-v2/), [PLINDER energy](../../results-data/plinder-energy/), [PLINDER sampling](../../results-data/plinder-sampling/) |
| Pharmacophore allocation | [Complete evaluated coverage grid and supporting data](../../results-data/cdpkit-pharmacophore-mixture/), plus the Qwen top-up receipt linked there |
| Flexibility-dependent budgets | [Policy, per-ligand records, and sensitivity results](../../results-data/casf-saturation-policy/) |
| Dataset size and generation cost | [Production summaries and source receipts](../../results-data/generation-production/) |

“Complete evaluation records” means preserving these inputs, per-molecule scores,
validity outcomes, and aggregation scripts so readers can reconstruct the paper's
numbers. It does not mean printing logs, file hashes, or every failed alignment
in the article. Existing compact records support the reported figures and tables;
large coordinate pools and full per-conformer records need permanent release
locations. The source archives distinguish current inputs from other experiments.

[Evaluation settings and alignment checks](../evaluation-settings/README.md)
identify the verified PoseBusters settings, available runtime evidence, and
the reference distance checks for all three panels.

## Remaining release work

- Package the exact evaluated coordinate pools and analysis environment with the
  code and index above; add permanent URLs/checksums. Existing records must stay
  attached to their model and panel identities.
- Where available, recover executed settings that manifests omit: external model
  weight/source versions, run-specific seed/retry overrides, Qwen's inherited
  benchmark decoding defaults, and PB environment/overrides. Current adapter
  defaults or production settings do not prove what an earlier benchmark run used.
  If a setting was not recorded, state that in the release notes instead of guessing.
- Full production structural validation is complete. Its passing counts and
  per-source molecule coverage are archived in `../../results-data/production-validation/`.
  Dataset-wide diversity/energy and downstream utility are separate analyses;
  permanent dataset deposition remains a publication task.

Ref input provenance is resolved in [the source verification](../selection-audit/ref-source/README.md).
The only upstream ref selection gap is the rationale for 212 additional omissions;
the exact subset is recorded. This current index supersedes obsolete open-item lists
in older evidence notes. Detailed training-source receipts remain available under
`../training-audit/`; they are not additional paper requirements.
