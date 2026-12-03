# CDPKit pharmacophore mixture-policy archive

This directory contains the compact evidence used for the manuscript's final
generator-allocation experiment. The source is the completed, zero-failure
`cdpkit_plinder22_exploration_v1` analysis in the benchmark repository.

The study tests four query families (individual ligand, individual interaction,
shared ligand, and shared protein), eight generation recipes, four cached-conformer
budgets, seven feature requirements, and three positional tolerances. Here, a budget
counts accepted cached conformers rather than generation attempts. The main
manuscript uses the prespecified stringent six-of-six, 0.5 Å setting. The
allocation decision is led by the shared-ligand family because its feature core is
supported across multiple ligand poses without using protein information. Individual
ligand provides ligand-only corroboration, while the protein-informed families test
binding-site relevance as secondary validation. The complete primary coverage grid is archived in
`coverage-primary.csv`; it is not reduced to cells that favor a particular
allocation.

Qwen's completed cache is separate from this sampling budget. Its original cache
contained 21,947 accepted conformers, and a completion pass made 59 additional
decoding attempts to retain 53 additions. The exact record is archived in
`../pharmacophore-query/pilot-qwen-topup-manifest.json`; corresponding LoQI timing
was not measured under a common execution protocol.

Reproduce the archive and manuscript assets from the paper repository root:

```bash
python jcim-overleaf/results-data/cdpkit-pharmacophore-mixture/archive.py
python jcim-overleaf/results-data/cdpkit-pharmacophore-mixture/render.py
```

The rendering step creates the main allocation figure and table, the complete
supporting tables, and supporting figures for all four families. `provenance.json` records source hashes and
`rendered-files.json` records the compact inputs and rendered outputs.

## Interpretation boundary

LoQI leads Qwen on the primary shared-ligand endpoint at budget 20, while Qwen
gains relative to LoQI as the library expands. At budget 1,000, the 90:10, 75:25,
and 50:50 mixtures span only 93.40--93.70% coverage, and their paired intervals do
not distinguish them. The result is therefore an allocation plateau, not a uniquely
established optimum. Diversity is a secondary selection axis: at budget 1,000,
Qwen, 90:10, 75:25, 50:50, and LoQI have 279.6, 273.6, 256.7, 220.5, and 100.7
mean clusters, respectively. Equal allocation remains a simple balanced policy;
Qwen-heavy allocations retain more breadth. The main display shows the three mixtures,
the pure sources, and the stronger shared-ligand RDKit control. The 25:75 allocation,
RDKit raw, all four query families, and the complete grid remain in the Supporting Information. No combined
coverage--diversity or coverage--runtime score is constructed, and
generation time is excluded because the generators were not benchmarked under a
common hardware and execution protocol.
