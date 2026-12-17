TORSIONAL DIVERSITY — MAIN FIGURE 8

Scope
Figure 8 in the Discussion compares acetazolamide torsional families and
experimental reference recovery. The detailed methods are in
evaluation-protocol-appendix.tex. The figure uses the supplied PLINDER pools.

Scientific content
- Three acetazolamide dihedrals: ring–sulfonyl C–S, ring-adjacent N–C, and amide
  C(=O)–N. The first two bonds contribute to the strict RDKit count; the third
  does not. Atom definitions are in molecule.json and the evaluation appendix.
- A subset of 430 original NExT-Mol samples lies within circular ±5 degree
  windows of 180 and 0 degrees for the two C–N angles. Other coordinates are
  not fixed by intervention. Sulfonyl orientations occupy all twelve 30-degree
  bins; their minimum covering circular arc is 323.03 degrees.
- All three 1,000-sample pools retain the existing pooled MDS coordinates.
  Displaying the three methods does not refit the frame. Category colors use
  the two C–N angles and the explicitly defined 90-degree boundary.
- Families I–IV contain 0/8/2/71 experimental references. NExT-Mol's counts are 359/2/431/208;
  it misses four of the eight references in family II (grey) and recovers all
  remaining references. The four misses all come from PDB entry 8DPO.
  The two NExT-Mol family II samples have C–S angles within 3° of zero.
  Angles for the missed references range from approximately 128° to 150°.
  Torsional Diffusion and Qwen recover all 81 references.
- Category frequencies are saved sample/observation counts, not equilibrium
  populations. The examples and angle choices are exploratory. The category of
  the four NExT-Mol misses is stable at 75, 90, and 105 degree boundaries, but
  category populations change. The association does not establish a causal
  generator mechanism, energy surface, or conformational pathway.
- Across 22 canonical molecules the broader structural count agrees with RDKit
  NonStrict and increases the count for ten molecules; the median stays five.
  This graph audit does not measure angle variability for all molecules.

Reproduction
From jcim-overleaf with NumPy, pandas, Matplotlib and RDKit available:

python results-data/torsional-diversity/render.py
python appendix-data/verify.py

Rendering reads only compact files in this archive and writes
figures/figure-torsional-diversity.{pdf,png,svg}, plus rendered-files.json.
It does not require the external conformer pickles, cleaned SDF directory,
Slurm, or the benchmark's landscape build tree. The verifier uses the canonical
plinder22-data/ nearest distances and reference records archived in the paper.

Files
figure_arrays.npz: all plotted coordinates, exact angles, category assignments,
canonical nearest distances in both directions, selected sample indices, and
22-molecule descriptor counts. Array rows preserve source-pool order.
evidence.json: numerical annotations and angle-window/boundary checks.
molecule.json: ordered template quartets, exact model IDs, labels, and colors.
reference_identities.csv: original and cleaned reference indices and PDB/system IDs.
family_counts_and_recovery.csv and angular_boundary_sensitivity.csv: reference
recovery by category and boundary checks.
molecule_counts.csv and bond_inventory.csv: all 22 descriptor comparisons and
explicit assignments for the 116 broader candidate bonds.
source-provenance.json, torsion-source-provenance.json,
qwen-source-provenance.json, descriptor-source-provenance.json: original input
paths/hashes, source model identities, and the version-pinned strict pattern.
Those original paths are provenance, not dependencies of the compact renderer.
rendered-files.json: input and artwork hashes for the current rendering.

Verification
The renderer checks the panel B counts against family_counts_and_recovery.csv.
The manuscript verifier checks figure placement, artwork and input hashes,
the dihedral classifications, unrounded reference distances, and the
PDB identities and C–S angles reported in the Discussion.
