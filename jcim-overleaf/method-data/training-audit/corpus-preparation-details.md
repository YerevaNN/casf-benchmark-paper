# Corpus preparation details

These details supplement the condensed corpus preparation account in the Supporting Information. Source records and hashes are listed in this directory’s README and `sources.json`.

For sources with predefined splits, test identities took precedence over validation,
and validation over training. Lower-priority rows matching protected identities were
excluded. KIBA-3D, OMol25-small, PubChem3D, and ZINC were then assigned splits in that
order, targeting 0.5% of each input pool's rows for each of validation and test.
Selection used whole InChIKey groups ranked deterministically with seed 42, so quotas
could be exceeded. Assigned holdout identities were respected; remaining
quotas were filled only with unassigned identities. Holdout candidates omitted because
of a quota were not returned to training. For nablaDFT, validation targeted 0.5% of its full collection, taking existing
validation matches first and filling the remainder from identities absent from the
other sources' retained training sets. Its predefined conformation test deliberately
retained molecular overlap with training, while its structure and scaffold tests
were protected by exact InChIKey matching. This is molecular separation, not scaffold
separation. GEOM-Revisited was also protected and retained as a separate test file.

After merging, exact equality meant identical coordinate-enriched strings, with no
rounding, coordinate alignment, or comparison of record names. Hash candidates were
confirmed by full-string comparison. Within each merged split, the first occurrence
was retained and removed records were linked to it through a provenance mapping.
This removed 1,734,217 training, 7,102 validation, and 7,557 test records, leaving
189,792,028, 1,802,906, and 5,553,421, respectively. No identical
strings occur within the merged files or across their splits. The separate
GEOM-Revisited file contains 23,404 records, of which 2,037 also occur in GEOM test;
this overlap is confined to test resources. Exact-string deduplication does not remove
all geometrically equivalent conformers or near-duplicates. Corpus split audits and
CASF/PLINDER exclusions address different forms of overlap.


The retained training records were shuffled with seed 20261012 without changing molecular strings or coordinates.
