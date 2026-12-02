# Provenance: `ref-hapmap3-b38` (REF_HAPMAP3_B38)

HapMap 3.3 SNPs on GRCh38 for the region panel: every biallelic PASS SNP of the Broad GATK-bundle `hapmap_3.3.hg38.vcf.gz` **inside R1–R7** (`datasets/_common/regions.bed`) **or anywhere on chr22** (the backbone, `datasets/_common/backbone_chr22_hm3.bed`). Written as a BED, a PLINK range file, an LDSC-style snplist and a list of `chr:pos:ref:alt` IDs. BUILD_PLAN step 6; decision in `docs/DECISIONS.md`.

Release: `ref-hapmap3-b38-v1`. Rebuild: `conda activate nftk-test-data && datasets/ref-hapmap3-b38/build.sh` (seconds once cached; the first run reads the remote file with tabix). `build.sh --verify` rebuilds into a temp dir and diffs against the committed `SHA256SUMS`.

## Files (prefix `ref_hapmap3_b38_panel`; plain text, tab-separated, karyotypic then position order)

| File | Columns | Use |
|---|---|---|
| `.bed` | `chrom  POS-1  POS  rsID  REF  ALT` (no header; standard 0-based BED) | `plink2 --extract bed0`, `bedtools`, `bcftools -R`; the legacy `hapmap_phase3_snps_b38.bed` column layout (CHR, start, end, RSID, REF, ALT) |
| `.range.txt` | `chrom  POS  POS  rsID` (no header; 1-based inclusive) | `plink2/plink --extract range` (what `ldsc_family`'s `hapmap3_bed` param is passed to) |
| `.snplist` | header `SNP A1 A2`; rsID, A1 = ALT, A2 = REF | `ldsc munge_sumstats.py --merge-alleles` (same layout as LDSC `w_hm3.snplist`); rsID-based filters (MR) |
| `.variant_ids.txt` | `chr<N>:<POS>:<REF>:<ALT>` | `plink2 --extract` on `core-1kg-hg38-panel-geno` (same ID scheme) |
| `.manifest.tsv` | counts | also committed as `manifest.tsv` |
| `SHA256SUMS` | | checksums of every asset above |

## Contents (v1)

- **57,340 SNPs**, one per position, every one with an rsID. Per region: R1 1,586; R2 2,799; R3 2,741; R4 919; R5 1,742; R6 1,605; R7 1,580. Per chromosome: chr1 1,586; chr2 2,799; chr10 2,741; chr19 2,661; chr22 47,553.
- The chr22 rows are exactly `datasets/_common/backbone_chr22_hm3.bed` (47,553; checked by `build.sh`), so R6/R7 are covered through chr22.
- No MAF filter (the same choice as the backbone, D1.3): the file is a strict superset of the LDSC HapMap3 list in these regions; consumers apply their own frequency filter (LDSC munging does).
- 7 chr22 records carry merged dbSNP IDs in the source (`rs9617611,rs12170671`); the first rsID is kept.
- Against `core-1kg-hg38-panel-geno-v1` (checked 2026-12-02): **53,173** SNPs match a fixture variant by `chr:pos:ref:alt` (chr1 1,532; chr2 2,703; chr10 2,656; chr19 2,508; chr22 43,774); `--extract range`/`bed0` with `--snps-only` selects 53,224 (51 extra SNP records at HapMap positions with other alleles). All 57,340 REF alleles match `ref-grch38-fasta-v1`.
- Size: **5.8 MB** for all release assets.

## Sources

| Source | URL | Version | Licence | Used for |
|---|---|---|---|---|
| HapMap 3.3 hg38 (Broad GATK resource bundle, public bucket) | `https://storage.googleapis.com/gcp-public-data--broad-references/hg38/v0/hapmap_3.3.hg38.vcf.gz` | file dated 2019-12-06 (the same file as `build_panel.sh` and the core genotype build) | International HapMap Project data are public with no restrictions on use; the Broad bundle is distributed openly | all sites |
| Region panel and backbone | `datasets/_common/regions.bed`, `datasets/_common/backbone_chr22_hm3.bed` | `nftk-panel-v1` | ours | slicing, chr22 check |

Read with remote tabix: chr22 is the shared slice in `datasets/_common/cache/panel/hapmap_3.3.hg38.chr22.vcf.gz` (fetched with `bcftools view -r chr22` if missing); R1–R7 with `bcftools view -r <regions> --regions-overlap pos`, cached in `datasets/_common/cache/ref_hapmap3/`.

**Why redistribution is allowed:** HapMap data are public, and this is a list of public SNP positions, alleles and rsIDs (no genotypes). The LDSC `w_hm3.snplist` from Zenodo (CC BY 4.0) is not used. Nothing here is derived from PMBB.

## Steps (`build.sh`)

1. Inputs: the chr22 slice and the R1–R7 slice of the HapMap 3.3 hg38 VCF (remote tabix, cached).
2. `bcftools view -f PASS -m2 -M2 -v snps` on both (R1–R7 again restricted with `-R regions --regions-overlap pos`), `bcftools query` CHROM, POS, ID, REF, ALT; keep the first rsID of merged IDs; `sort -u`; order chr1, chr2, chr10, chr19, chr22, then by position.
3. Write `.bed` (POS-1, POS), `.range.txt` (POS, POS), `.snplist` (rsID, ALT, REF), `.variant_ids.txt`.
4. Checks: chr22 rows equal the committed backbone; all non-chr22 rows lie inside `regions.bed`; every ID is `rs<digits>`; no duplicate rsIDs or variant IDs.
5. `manifest.tsv`, `SHA256SUMS`.

**Determinism:** no random steps; plain text sorted with `LC_ALL=C`, so the bytes are identical across rebuilds (checked 2026-12-02 with `--verify`, bcftools/htslib 1.25).

## Not included (and why)

- `hm3_no_MHC.list`: the panel has no chr6, so it would be identical to `.snplist`.
- HapMap allele frequencies: frequencies in the fixture's own samples come from `plink2 --freq` on `core-1kg-hg38-panel-geno`.
- Other chromosomes: outside the panel (BUILD_PLAN § D1).
