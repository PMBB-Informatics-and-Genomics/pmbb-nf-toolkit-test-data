# REF_VEP_DBNSFP: dbNSFP for the VEP dbNSFP plugin (instructions only)

**Storage: instructions only.** No dbNSFP data is in this repo or its releases, and none may be
added. Download steps: `DOWNLOAD.md`. CI stand-in: `SYN_VEP_PLUGIN_OUTPUTS` (synthetic, same
header, in the VEP pipeline repo; follow-up). BUILD_PLAN step 10.

## Source

| Item | Value (checked 2026-12-02) |
|---|---|
| Provider | dbNSFP, <https://www.dbnsfp.org> (Genos Bioinformatics LLC) |
| Version used by the pipelines | 4.9a (academic branch), GRCh38 (`dbNSFP4.9a/dbNSFP4.9a_grch38.gz`). Current release on the site: 5.4a; 5.x keeps the 4.x variant-table format. |
| Download | <https://www.dbnsfp.org/download>: register with an institutional email, receive an access code, then request download links. Formats: one zip (~50 GB) with per-chromosome variant tables `dbNSFP<v>_variant.chr<N>.gz`, the gene table and `search_dbNSFP`; and a single tabix-indexed BGZF variant file per build, "ready for use with Ensembl VEP and SnpSift". |
| Licence | Academic branch: free for academic and non-commercial use under **CC BY-NC-ND 4.0**; users must also follow the licences of its components (listed in the release README). Commercial branch: paid licence (<https://www.dbnsfp.org/license>). |
| Format | Tab-separated, first line is the header `#chr  pos(1-based)  ref  alt  aaref  aaalt  rs_dbSNP  hg19_chr  hg19_pos(1-based) ...` (column list: <https://dist.genos.us/release/dbNSFP5.4a_variant.columns.txt>). GRCh38 chromosome in column 1, **bare names** (`1`, `22`, `X`). |
| VEP plugin | `dbNSFP.pm`, VEP_plugins `release/113` (<https://github.com/Ensembl/VEP_plugins/blob/release/113/dbNSFP.pm>): reads one bgzipped file indexed with `tabix -s 1 -b 2 -e 2`; matches on position, alt allele, `aaref`, `aaalt`; reads the dbNSFP version from the file name. |

## Why we don't redistribute it

- **No-derivatives licence.** CC BY-NC-ND 4.0 forbids sharing adapted material, so even a sliced
  panel subset may not be published; and NC conflicts with a public, unrestricted release.
- **Registered download.** The provider requires each user to register and request their own
  download links (README rule: "the provider requires users to make an account" → instructions
  only).
- **Components with their own terms.** Several upstream scores in dbNSFP carry their own
  non-commercial terms (the provider says so on its download page and lists them in the release
  README).
- There is no public, account-free host to fetch from at run time, so CI cannot fetch it either.

## `build.sh` (run by the user on their own download)

`build.sh [--sites VCF] [--regions BED] [--out DIR] <dbNSFP<v>.zip | VEP-ready .gz>`

1. Region list: `datasets/_common/regions.bed` (R1-R7, GRCh38, chr-prefixed), converted to the
   input's chromosome naming (dbNSFP: bare names). The chr22 HapMap3 backbone is not used: VEP
   plugins annotate the variants in the panel regions, and the backbone holds only SNP positions.
2. From the zip: lists members and streams `dbNSFP<v>_variant.chr{1,2,10,19,22}.gz` with
   `python3 -I` + `zipfile` (nothing is unzipped to disk), keeps rows whose column 1/2 position is
   inside a region (`start < pos <= end`), checks the header is the same in every chromosome file,
   and sorts by position within each chromosome (`LC_ALL=C sort -k2,2n`). Output name
   `dbNSFP<v>_grch38.panel.gz`, so the plugin still reads the version.
3. From a VEP-ready (bgzipped, tabix-indexed) file, local or URL: `tabix -h -R regions`. Output
   name `<input name>.panel.gz`.
4. Optional `--sites VCF`: keep only rows whose chromosome + position is a site in the VCF.
5. `bgzip`, `tabix -s 1 -b 2 -e 2`. Header, all columns and the input's chromosome naming are
   kept (the VEP tabix plugins match `chr22` and `22` both ways).
6. `BUILD_INFO.tsv` (input file name, regions, sites) and `CONTENT_SHA256` (row count and sha256 of
   the decompressed text, independent of the bgzip version).

Determinism: no random steps; `LC_ALL=C` sorting; same input gives the same bytes (checked twice
on a fabricated zip and a fabricated VEP-ready file in the dbNSFP layout, 2026-12-02: identical
`sha256sum` of every output file). Size of a real panel slice: not measured (we do not hold the
data); the panel is ~10 Mb of the ~3.1 Gb genome, so expect well under 1% of the input.

Tools: `datasets/_common/environment.yml` (`python`, `htslib` tabix/bgzip, `bcftools` for `--sites`).

## Format (for the synthetic stand-in)

`SYN_VEP_PLUGIN_OUTPUTS` should ship a file named `dbNSFP4.9a_grch38.gz` (the version in the name
matters) with the 4.9a header line, at least the columns the VEP plugin config requests
(`aaref`, `aaalt`, `Ensembl_transcriptid`, `REVEL_score`, `SIFT_pred`, `Polyphen2_HVAR_pred`,
`LRT_pred`, `MutationTaster_pred`, ...), fabricated values, rows for the fixture's missense
variants, bgzipped and indexed with `tabix -s 1 -b 2 -e 2`.
