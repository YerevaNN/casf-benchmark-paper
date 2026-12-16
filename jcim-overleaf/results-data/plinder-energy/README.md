# Energy dispersion in Figure 2 and Supporting Figure S1

Saved per-molecule energy SDs are aggregated by their median across molecules.
No energies, geometries, PoseBusters membership or clustering are recalculated.
The archived evaluator matches the recorded source hash; its MMFF94s scoring and
energy-summary functions match both current evaluation checkouts. `export.py`
checks the imported energy records against upstream records for all ten methods.
The protocol removes and rebuilds hydrogens, evaluates a single point without
optimization, uses nonbonded threshold 100 and ignores interfragment interactions.
Population standard deviation uses ddof=0.

Energies use PB-passing subsets; PLINDER cluster counts use full supplied pools.
Both summaries use molecules with defined energy SD: 21 for FlowR (no passing
4-hydroxytamoxifen conformer), 22 for every other method. This is why FlowR's mean
cluster count here differs from Table 1. All 192,356 passing conformers have finite
energy. Individual conformer energies and per-molecule means were not exported by
this PLINDER pipeline. The corresponding two columns in the
[companion CSV](../energy-summary.csv) are blank for PLINDER.
The file retains the original values for all 32 panel and method combinations.
SDs are within-entry population SDs. The median and mean summarize these SDs
across entries with defined values. Core/ref paired differences subtract
the stored ChEMBL3D-PB mean energy for each matched entry before taking the
median. The sole undefined energy was a FlowR conformer on PDBbind ref.
The 4-hydroxytamoxifen exception on PLINDER is an empty passing pool.

```bash
python jcim-overleaf/results-data/plinder-energy/export.py
python jcim-overleaf/results-data/plinder-energy/render.py
python jcim-overleaf/results-data/core-ref-protocol/build_energy_table.py
python jcim-overleaf/results-data/plinder-energy/verify.py
```

Only export requires access to the recorded evaluation checkouts. Rendering uses
archived CSVs. Figure 2 shows individual PLINDER energy SDs and their median
alongside mean cluster counts at 0.5 Å. One minimized torsion value below
0.001 kcal/mol is marked with a triangle on the logarithmic axis.

Figure S1 uses the archived per-entry files for [CASF core](../../energy-data/per_molecule.csv)
and [PDBbind ref](../core-ref-protocol/ref/per_molecule.csv). Both panels use
the passing ensembles at each entry's ChEMBL count, including the stored
baseline in a separate row. Each row reports the number of entries with a
defined energy SD and the mean cluster count at 0.5 Å for those same entries.
The boxes and median ticks show the middle 50% and median of the entry SDs.
Quartiles use linear interpolation on the original values, including zeros
and extremes. All displayed quartiles are positive and share a logarithmic
scale. Both panels follow increasing CASF core mean cluster count. Figure 2
retains the PLINDER ordering. The plotted summaries are in `figure-points.csv`.

Protocol/source checks are in `protocol-audit.json`; rendering input/output hashes
are in `rendered-files.json`. Source snapshots are evidence, not pipeline entry points.
