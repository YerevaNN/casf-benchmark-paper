# Production output formats

Saved outputs
retain method, structure, attempt, seed, and coordinate identity. Qwen uses
topology records with float32 coordinate arrays and Parquet metadata; LoQI uses
topology metadata and compressed float32 coordinate arrays with per-attempt
offsets. Their hydrogen conventions and atom order must be preserved when reading
or combining records.


Public reader instructions, pinned source versions, and checksums remain release TODOs. This note records the format description; it does not establish publication or quality qualification of the dataset.
