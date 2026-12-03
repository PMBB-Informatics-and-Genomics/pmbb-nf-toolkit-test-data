# Provenance: `syn-saige-extdata-geno` (SYN_SAIGE_EXTDATA_GENO)

The SAIGE package's example genotypes and the per-test variants of them (split by chromosome, chunked, allele-flipped, PLINK 2 and BGEN copies) that the SAIGE family, Plink_2.0_GWAS, Plink2_Score and Plink_Clump tests use. One copy of each file. BUILD_PLAN step 11. Use it with `syn-saige-extdata-pheno-v1` (phenotypes) and `syn-cohort-tables-v1` (`saige_extdata.*` cohort tables).

Release: `syn-saige-extdata-geno-v1`, 53 assets + `SHA256SUMS`, 41 MB. Rebuild: `conda activate nftk-test-data && datasets/syn-saige-extdata-geno/build.sh` (seconds once the cache is warm). `build.sh --verify` rebuilds into a temp dir and diffs against the committed `SHA256SUMS`. Rebuilds are byte-identical: every file is either copied from a pinned commit or made by a pure-Python script, and `build.sh` checks each against the sha256 in `manifest.tsv`.

**No real coordinates.** These are simulated genotypes on fake positions (chromosomes 1–2 or 1–22, positions 1..N, IDs `rs1`…). They are not on GRCh38 and are not sliced to the region panel (`regions.bed`). Use `core-1kg-hg38-panel-geno` for anything that needs real coordinates. Samples are simulated (IDs `1a1` … `1a10000`), not people.

## Files

`manifest.tsv` lists every asset with its sha256 and source. Groups:

| Prefix / file | Samples × variants | What | Used by |
|---|---|---|---|
| `genotype_100markers_2chr.{bed,bim,fam}` | 10,000 × 100 (chr1: 90, chr2: 10) | SAIGE `extdata/input` PLINK 1 fileset | `step2_*` (whole-genome prefix) |
| `genotype_100markers_2chr.{bgen,bgen.bgi,sample}` | same | SAIGE BGEN v1.2 + index + sample file | `step2_bgen_prefix`, `bgen_samplefile` |
| `genotype_100markers_2chr.{vcf.gz,vcf.gz.csi}` | same | SAIGE VCF | VCF input tests |
| `genotype_100markers_2chr.{pgen,pvar,psam}` | same | PLINK 2 copy | `--pfile` tests |
| `genotype_100markers_2chr.chr{1,2}.{bed,bim,fam}` | 10,000 × 90 / 10 | split by chromosome | `step2_plink_prefix` / `plink_chr_prefix` = `…/genotype_100markers_2chr.chr` |
| `genotype_100markers_2chr.chr{1,2}.{pgen,pvar,psam}` | same | PLINK 2 split | `step2_pgen_prefix`, Plink2_Score, Plink_Clump |
| `genotype_100markers_2chr.chr{1,2}.{bgen,bgen.bgi}` | same | BGEN split (sample file: `genotype_100markers_2chr.sample`) | `step2_bgen_prefix` = `…/genotype_100markers_2chr.chr` |
| `genotype_100markers_2chr.chr1_chunk{1,2}.*`, `.chr2_chunk1.*`, `genotype_100markers_2chr.chunk_list.txt`, `chunks_manifest.tsv` | 10,000 × 50 / 40 / 10 | chunked PLINK 1 filesets and their manifest | SAIGE GWAS chunking test (`chunks_manifest`) |
| `genotype_100markers_2chr_flip.chr{1,2}.{bed,bim,fam}` | 10,000 × 180 / 20 | allele-flip fixture: every variant twice, once with A1/A2 swapped and genotypes inverted (`<id>_flip`, position + 1,000,000). Made by `scripts/make_alt_major_fixture.py` | SAIGE GWAS alt-major test (saigegit/SAIGE#206) |
| `nfam_100_nindep_0_step1_includeMoreRareVariants_poly.{bed,bim,fam}` | 1,000 × 128,868 (all on chr1) | SAIGE step-1 (null model / GRM) fileset | `step1_plink_prefix` |
| `nfam_100_nindep_0_step1_includeMoreRareVariants_poly_22chr.bim` | 128,868 | the same variants spread over chr1–22 (LOCO tests) | see note below |
| `nfam_100_nindep_0_step1_includeMoreRareVariants_poly_22chr_random1000.{bed,bim,fam}` | 1,000 × 1,000 | 1,000 random step-1 markers on chr1–22 | ExWAS / gene-burden `exome_plink_prefix`, `step1_plink_prefix` |
| `test_svp_snplist.txt` | 7 rows | SNP list (4 tab-separated columns, last = variant ID; includes a duplicate ID and an ID not in the data) | Single-variant PheWAS `snplist` |
| `SAIGE_LICENSE_GPL-3.0.txt` | | SAIGE's licence text (GPL-3.0), shipped with the data as GPL requires | |

**`_22chr` prefix.** Upstream SAIGE ships `nfam_…_poly_22chr.bed` and `.fam` byte-identical to `nfam_…_poly.bed` and `.fam` (32 MB); only the `.bim` differs. To avoid publishing the 32 MB bed twice, only `_22chr.bim` is published. To use the `_22chr` prefix, copy or link `nfam_…_poly.bed` → `nfam_…_poly_22chr.bed` and `nfam_…_poly.fam` → `nfam_…_poly_22chr.fam` after download.

Identical bytes under two names (kept so each prefix is complete): `genotype_100markers_2chr.chr2_chunk1.{bed,bim}` = `genotype_100markers_2chr.chr2.{bed,bim}`; the chunk `.fam` files = `genotype_100markers_2chr.fam`; `genotype_100markers_2chr_flip.chr{1,2}.fam` = `genotype_100markers_2chr.chr{1,2}.fam` (space-delimited, FID 0); all `.psam` files are the same (`#FID IID SEX`, FID = IID).

## How it is made

`build.sh` reads `manifest.tsv` (`out_name`, `sha256`, `source`, `path`), downloads every file from its pinned commit into `datasets/_common/cache/saige-extdata/by-sha256/` (once), checks its sha256, copies it to `out/` under `out_name`, then runs `scripts/make_alt_major_fixture.py` on `genotype_100markers_2chr.chr{1,2}` to make the `_flip` filesets, checks every output against `manifest.tsv`, and writes `SHA256SUMS`. The flip fixture matches the copy in the SAIGE family repo byte for byte.

`scripts/make_alt_major_fixture.py` is copied (plus an origin note) from the SAIGE family pipeline's `unit_tests/lib/` (MIT, our code), as the inventory recipe asks.

## Sources

| Source | Pinned commit | Licence | Files |
|---|---|---|---|
| SAIGE, <https://github.com/saigegit/SAIGE>, `extdata/input/` (package v1.5.3) | `99f9346fb7c79841db490c81b5bcb7bf751b9df7` (main, 2026-11-18) | GPL-3.0 (`LICENSE`; `DESCRIPTION` says GPL >= 2) | `source = SAIGE` rows: `genotype_100markers_2chr.*` (bed/bim/fam/bgen/bgi/sample/vcf.gz/csi), `nfam_…_poly.*`, `_22chr.bim`, `_22chr_random1000.*`; `LICENSE` |
| PMBB nf-toolkit SAIGE family, <https://github.com/PMBB-Informatics-and-Genomics/pmbb-nf-toolkit-saige-family>, `test_data/` | `b4d489187efe2f7235e80e19e0a4d5b2483ae7e4` (main, 2026-11-30) | repo MIT; the files are derived from SAIGE extdata (split, chunked, converted with PLINK), so GPL-3.0 applies to them | `source = SFAM` rows: PLINK 2 and BGEN copies, chromosome splits, chunks, `chunks_manifest.tsv`, `test_svp_snplist.txt`; the `_flip` files are rebuilt here and checked against this repo's copies |

Raw URLs: `https://raw.githubusercontent.com/saigegit/SAIGE/<commit>/extdata/input/<path>` and `https://raw.githubusercontent.com/PMBB-Informatics-and-Genomics/pmbb-nf-toolkit-saige-family/<commit>/test_data/<path>`.

## Deduplication (checked 2026-12-02)

The SAIGE family repo holds 303 `test_data/` files (≈ 275 MB) with 99 distinct contents; Plink_2.0_GWAS, Plink2_Score and Plink_Clump hold further copies of the chromosome-split filesets. Every genotype file they use is in this release once. Matching was by git blob hash against the SAIGE tree at the pinned commit and the public pipeline repos at their current `main`. Choices:

- **Two PLINK 2 variants of `genotype_100markers_2chr.chr{1,2}.pgen/.psam`.** SGBP, Plink_2.0_GWAS, Plink2_Score and Plink_Clump use one (pgen header: reference alleles provisional; psam `#FID IID SEX`). Only the SAIGE GWAS plink2 test uses the other (pgen header: reference alleles known, 1 byte different; psam `#IID SEX`). Same samples, variants and genotypes. Published: the first. The GWAS plink2 test should switch to it.
- **Not published, because broken in the source repo:** `SVP/test_config_svp_no_annot_with_grm/Input/nfam_…_poly_22chr.bed` (8.4 MB, a truncated copy: its size is not 3 + 250 × 128,868 bytes; use the full bed as above) and `SGATE/*/Input/genotype_100markers.bim` (actually a copy of a `.bed`).
- **Not published, because no test reads them:** `genotype_100markers.*` (the 1-chromosome SAIGE set in the SGATE/SVP folders), `genotype_100markers_2chr.vcf` (uncompressed copy of the `.vcf.gz`), PLINK `.nosex`/`.log` files, `samplefileforbgen_*.txt`.
- **Published elsewhere, not here:** cohort tables (`syn-cohort-tables-v1`, `saige_extdata.*`), phenotypes (`syn-saige-extdata-pheno-v1`), the sparse GRM (`SYN_SAIGE_SPARSE_GRM`, stays in the pipeline repo), toy group/gene-location files (`SYN_SAIGE_GROUP_FILES`, `SYN_GENE_LOC_TOY`), the PheWAS-meta fixture (`SYN_PHEWAS_META_FIXTURE`).

## Why redistribution is allowed

SAIGE's example data is published in its GitHub repo under GPL-3.0, which allows redistribution (with the licence text, shipped here as `SAIGE_LICENSE_GPL-3.0.txt`, and the source location above). The derived files are already public in our own MIT-licensed pipeline repo. All genotypes and sample IDs are simulated; nothing is derived from PMBB or any real person.
