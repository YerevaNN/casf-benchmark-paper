# Ref source verification

The 4,838 ligand input files are a subset of the **PDBbind v2020 refined set**
(July 2021 index), not the CASF-2016 release. Every file in the local ZIP is
byte-identical to the corresponding official v2020 general-set ligand MOL2 file,
and every ID appears in the official refined-set index. This verifies atom order,
coordinates, bond records, charges, hydrogens, and preparation headers together;
it is stronger than an ID or geometric-similarity match.

Official sources, obtained from the PDBbind download page:

- https://www.pdbbind-plus.org.cn/download
- https://static.pdbbind-plus.org.cn/v2020-renew_website/PDBbind_v2020_plain_text_index.tar.gz
- https://static.pdbbind-plus.org.cn/v2020-renew_website/PDBbind_v2020_mol2.tar.gz

The official index contains 5,316 entries. Our frozen input contains 4,838 and
omits 478: all 266 CASF-2016 core entries present in the v2020 refined set, plus
212 others. All 285 original core IDs were checked; the other 19 are not members
of this refined release. The reason for omitting the additional 212 has not been
recovered and must not be invented from descriptor checks. `membership.csv`
explicitly defines the subset and enables its exact reconstruction from the
official files regardless of that missing rationale. The final 1,044 entries are
all present in the verified subset. Downstream selection and results are unchanged.

`provenance.json` gives archive/index hashes and verification counts.
`membership.csv` records every refined-set ID, subset/core/final-panel membership,
and per-file hashes. The local extracted input directory also matches every ZIP
member exactly. The ZIP includes an unrelated editor temporary file; only its
4,838 MOL2 members are evaluation inputs.

To repeat the source comparison, download the two official archives and run:

```bash
python verify_source.py --local-archive /path/to/ligands_REF_set.zip \
  --index-archive /path/to/PDBbind_v2020_plain_text_index.tar.gz \
  --ligand-archive /path/to/PDBbind_v2020_mol2.tar.gz
```

Without arguments, `verify_source.py` checks the archived membership/counts and
final panel against the paper. Raw official structures are not copied into this
paper repository. The official source README recommends Liu et al., *Acc. Chem.
Res.* 2017, 50, 302–309, DOI 10.1021/acs.accounts.6b00491, for citing PDBbind;
the exact release URLs above identify the data used in this verification.
