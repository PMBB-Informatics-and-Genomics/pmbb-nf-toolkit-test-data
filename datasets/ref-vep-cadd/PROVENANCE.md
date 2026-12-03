# REF_VEP_CADD: CADD v1.7 GRCh38 scores for the VEP CADD plugin (instructions only)

**Storage: instructions only.** No CADD data is in this repo or its releases, and none may be
added. Download steps: `DOWNLOAD.md`. CI stand-in: `SYN_VEP_PLUGIN_OUTPUTS` (synthetic, same
header, in the VEP pipeline repo; follow-up). BUILD_PLAN step 10.

## Source

| Item | Value (checked 2026-12-02) |
|---|---|
| Provider | CADD (University of Washington, HudsonAlpha, Berlin Institute of Health), <https://cadd.gs.washington.edu/download> (mirror <https://cadd.bihealth.org/download>) |
| Version | CADD v1.7, GRCh38 |
| Files (pinned in `build.sh`) | `https://krishna.gs.washington.edu/download/CADD/v1.7/GRCh38/whole_genome_SNVs.tsv.gz` (md5 `88577a55f1cd519d44e0f415ba248eb9`, ~81 GB) and `.../gnomad.genomes.r4.0.indel.tsv.gz` (md5 `4b9c685c96d396af4d001c2f7dd9d8f9`, 1,257,151,321 bytes, last modified 2024-01-11), each with a `.tbi` (md5s from the server's `MD5SUMs`). Same files on the DE mirror `https://kircherlab.bihealth.org/download/CADD/v1.7/GRCh38/`. |
| Licence | Download page: "CADD scores are freely available for all non-commercial applications"; commercial use needs a licence (<https://els2.comotion.uw.edu/product/cadd-scores>). The folder's `COPYRIGHT` file and every file header: "(c) University of Washington, Hudson-Alpha Institute for Biotechnology and Berlin Institute of Health at Charité - Universitätsmedizin Berlin 2013-2023. All rights reserved." No redistribution right is granted. |
| Format | Tab-separated, bgzipped, tabix-indexed; header `##CADD GRCh38-v1.7 (c) ...` then `#Chrom  Pos  Ref  Alt  RawScore  PHRED`; **bare chromosome names** (`1`, `22`). The `_inclAnno` files have the same first four columns plus annotations. |
| VEP plugin | `CADD.pm`, VEP_plugins `release/113` (<https://github.com/Ensembl/VEP_plugins/blob/release/113/CADD.pm>): `--plugin CADD,snv=<file>,indels=<file>`; reads only the scores, so the score-only files are enough ("It is therefore sufficient to use CADD files without the additional annotations"). |

## Why we don't redistribute it

- **Licence.** Non-commercial use only and "All rights reserved": publishing a slice in a public
  repo would redistribute it, including to commercial users.
- No account is needed, so users (not CI) can fetch it themselves, and `build.sh --remote` slices
  the panel straight from the CADD server with remote tabix. Pipeline CI must not do this: it
  would make CI depend on an academic server and on the licence terms; it uses the synthetic
  stand-in instead.

## `build.sh` (run by the user)

`build.sh [--sites VCF] [--regions BED] [--out DIR] [--verify] (--remote | SNV_FILE [INDEL_FILE])`

1. Inputs: the pinned v1.7 URLs (`--remote`) or local bgzipped + tabix-indexed CADD files (any
   CADD release/build; `_inclAnno` files work too). Remote `.tbi` files are cached in
   `datasets/_common/cache/vep-cadd/idx/` (gitignored).
2. Region list: `datasets/_common/regions.bed` (R1-R7, GRCh38, chr-prefixed) converted to the
   input's chromosome naming (read with `tabix -l`). The chr22 HapMap3 backbone is not used.
3. `tabix -h -R regions <file>`: all rows overlapping R1-R7, with the header.
4. Optional `--sites VCF`: keep only rows whose chromosome + position is a site in the VCF.
5. `bgzip`, `tabix -s 1 -b 2 -e 2`. Output `out/<input name>.panel.tsv.gz` + `.tbi`, same
   columns, header and chromosome naming as the input (the VEP tabix plugins match `chr22` and
   `22` both ways).
6. `BUILD_INFO.tsv` (inputs as URLs or file names, regions, sites) and `CONTENT_SHA256` (row count
   and sha256 of the decompressed text of each slice, independent of the bgzip version).
7. `--verify`: compares `out/CONTENT_SHA256` with the committed `CONTENT_SHA256` (meaningful for
   `--remote` with the default panel and no `--sites`).

## Build record (2026-12-02, htslib/bcftools 1.25)

`build.sh --remote` with the default panel, run twice (second run with `--out` elsewhere):

| Output | Rows | Size | content sha256 (decompressed) |
|---|---|---|---|
| `whole_genome_SNVs.panel.tsv.gz` | 29,999,997 (10 Mb x 3 alt alleles, minus 1 position without scores) | 280 MB (+ 9 KB `.tbi`) | `45acb550d05bfcad3845881e34a3dfc34124990346a0fc8f350b36111a961cd3` |
| `gnomad.genomes.r4.0.indel.panel.tsv.gz` | 399,936 | 4.5 MB | `044913b161c5b4ab558989a8a6c02c845add3b8d87c07202966d837a5a5a0c03` |

Both runs gave byte-identical output files (every `sha256sum` equal), and a third run with
`--verify` matched the committed `CONTENT_SHA256`. Wall time ~2-3 min per run on a home
connection (remote tabix reads only the panel's BGZF blocks). The rows are recorded in
`CONTENT_SHA256` (hashes only, no data) so users can check their slice.

## Format (for the synthetic stand-in)

`SYN_VEP_PLUGIN_OUTPUTS` should ship `whole_genome_SNVs.tsv.gz` and
`gnomad.genomes.r4.0.indel.tsv.gz` (+ `.tbi`, `tabix -s 1 -b 2 -e 2`) with a `##CADD GRCh38-v1.7`
comment line, the column header `#Chrom	Pos	Ref	Alt	RawScore	PHRED`, rows for the fixture's SNVs
(all three alternative alleles per position, as in CADD) and indels, and fabricated scores
(RawScore about -2 to 10, PHRED 0 to 99, monotonic in RawScore).
