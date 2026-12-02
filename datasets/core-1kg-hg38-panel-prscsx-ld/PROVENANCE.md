# CORE_1KG_HG38_PANEL_PRSCSX_LD: PRS-CSx LD reference built from the 1000G 30x panel

A small LD reference in the exact file layout PRS-CSx reads (`--ref_dir`, "1kg" names), built by
this repo from open 1000 Genomes genotypes. It is the CI stand-in for the real PRS-CSx panels,
which we don't redistribute (`REF_PRSCSX_LD_PANELS`, see `../ref-prscsx-ld-panels/`).
BUILD_PLAN step 8. Release: `core-1kg-hg38-panel-prscsx-ld-v1`.

## Files (release assets)

| Asset | Size | Content |
|---|---|---|
| `snpinfo_mult_1kg_hm3` | 4.4 MB | `CHR SNP BP A1 A2 FRQ_{AFR,AMR,EAS,EUR,SAS} FLP_{AFR,AMR,EAS,EUR,SAS}`, 53,164 SNPs |
| `ldblk_1kg_afr.tar.gz` | 21.7 MB | `ldblk_1kg_afr/ldblk_1kg_chr{1,2,10,19,22}.hdf5` + `snpinfo_1kg_hm3`; 49,567 SNPs |
| `ldblk_1kg_amr.tar.gz` | 17.4 MB | same layout; 47,986 SNPs |
| `ldblk_1kg_eas.tar.gz` | 10.5 MB | same layout; 40,407 SNPs |
| `ldblk_1kg_eur.tar.gz` | 13.2 MB | same layout; 44,510 SNPs |
| `ldblk_1kg_sas.tar.gz` | 14.0 MB | same layout; 44,824 SNPs |
| `prscsx_ld.blocks.tsv` | 22 kB | `CHR BLOCK SEG START_BP END_BP N_SNPS`: the 700 LD blocks |
| `prscsx_ld.manifest.tsv` | <1 kB | counts |

Total 81 MB. Use in CI (download only the populations a test needs):

```bash
gh release download core-1kg-hg38-panel-prscsx-ld-v1 --repo PMBB-Informatics-and-Genomics/pmbb-nf-toolkit-test-data \
  -D ld_ref -p snpinfo_mult_1kg_hm3 -p 'ldblk_1kg_eur.tar.gz' -p 'ldblk_1kg_afr.tar.gz'
for f in ld_ref/ldblk_1kg_*.tar.gz; do tar -xzf "$f" -C ld_ref; done
python PRScsx.py --ref_dir=ld_ref --pop=EUR,AFR --chrom=1,19 ...
```

## How it differs from the real PRS-CSx panels

| | Real (upstream) | This stand-in |
|---|---|---|
| Samples | 1000G phase 3 (or UK Biobank) per superpopulation | 1000G 30x, the repo's 100 samples per superpopulation (`datasets/_common/samples.tsv`) |
| SNPs | ~1.3M HapMap3 SNPs genome-wide | 53,164 HapMap 3.3 SNPs in R1–R7 + the chr22 backbone |
| `BP` | GRCh37 | **GRCh38** (repo convention) |
| LD blocks | LDetect blocks per population | our own blocks of 50–100 SNPs cut at the largest 1000G genetic-map gap, same for every population |
| `CHR` | integer | integer (`1`, `2`, `10`, `19`, `22`): PRS-CSx does `int(CHR)`, so the repo's `chr` prefix can't be used in these files |

`SNP` is the HapMap rsID. 22,232 of the 53,164 rsIDs are in the upstream PRS-CS HapMap3 SNP set
(the rsIDs a pipeline's upstream-derived b37/b38 map would recognise); the rest are extra
HapMap 3.3 sites. Every SNP is a variant of `CORE_1KG_HG38_PANEL_GENO`
(`chr<N>:<POS>:<REF>:<ALT>` there; join on CHR + BP or on the HapMap rsID).

## Sources

| Source | Version / URL | Licence | Used for |
|---|---|---|---|
| `CORE_1KG_HG38_PANEL_GENO` (this repo) | release `core-1kg-hg38-panel-geno-v1`; rebuilt locally by `../core-1kg-hg38-panel-geno/build.sh` if missing | 1000 Genomes: open, no restrictions (IGSR data reuse policy) | genotypes (500 samples) |
| 1000G 30x phased panel subset | `datasets/_common/cache/1kg_panel/` from `datasets/_common/fetch_1kg_panel.sh` (NYGC 20220422 phased VCFs) | as above | `INFO/CM` genetic-map positions for block boundaries |
| HapMap 3.3 hg38 sites | `https://storage.googleapis.com/gcp-public-data--broad-references/hg38/v0/hapmap_3.3.hg38.vcf.gz` (Broad public references bucket; remote tabix: chr22 slice in `cache/panel/`, R1–R5 slice in `cache/prscsx/`) | HapMap: public, released without restriction | SNP set and rsIDs |
| PRS-CSx file format | `https://github.com/getian107/PRScsx` commit `bdf5f30e5e5e9aa9f357ec31b4d0eca7d155e9a8` (`parse_genet.py`) | MIT | format only; no upstream data used |

**Why this may be redistributed:** every input is open 1000 Genomes / HapMap data, and the LD
values are computed here. No file from the upstream PRS-CSx panels is used or copied.

## Steps (`build.sh`)

1. **SNP set.** HapMap 3.3 hg38 biallelic PASS SNPs with an `rs` ID, inside R1–R7
   (`regions.bed`, by POS) or at a chr22 backbone position (`backbone_chr22_hm3.bed`), whose
   `chr:pos:ref:alt` is a variant of the core genotype fixture (so REF/ALT match the GRCh38
   reference and the fixture's filters apply: MAC ≥ 3 in regions, MAF ≥ 0.01 on the backbone).
   Positions or rsIDs that occur more than once are dropped. 53,166 candidates.
2. **Per-population inclusion.** For each superpopulation (100 samples, 200 alleles) a SNP is in
   that population's panel if its minor allele count is ≥ 2 (MAF ≥ 0.01). Otherwise its
   `FRQ_<pop>` and `FLP_<pop>` are 0, as upstream. SNPs in no population are dropped (2).
3. **Alleles.** In `snpinfo_mult_1kg_hm3`, `A1` = ALT, `A2` = REF and `FRQ_<pop>` = ALT frequency.
   In each `ldblk_1kg_<pop>/snpinfo_1kg_hm3`, `A1` is that population's minor allele (ALT on a
   tie) and `MAF` its frequency; `FLP_<pop>` = +1 if that `A1` is ALT, else −1. The population's
   LD matrix is in its own `A1` coding, so PRS-CSx's flip step is exercised.
4. **Blocks.** SNPs are grouped into segments (each region, and each stretch of the chr22
   backbone between R6/R7). A segment of more than 100 SNPs is cut greedily into blocks of 50–100
   consecutive SNPs, each cut at the largest `INFO/CM` gap between neighbours (earliest on ties).
   700 blocks: R1 20, R2 37, R3 34, R4 11, R5 22, R6 20, R7 20, backbone 536. The same blocks are
   used for every population; SNPs not in a population are left out of its blocks.
5. **LD.** Genotypes from `plink2 --export A-transpose`. Pearson r of allele counts in the
   population's 100 samples, computed exactly from integer cross-products (no BLAS), rounded to
   6 decimals, diagonal 1. Checked against `plink2 --r-unphased` on a sample block (identical).
6. **HDF5.** One file per chromosome; groups `blk_1..blk_K` in position order, each with
   `ldblk` (float64, K×K, gzip 9 + shuffle) and `snplist` (fixed-length bytes rsIDs), as upstream.
   `track_times=False`, so no timestamps.
7. **Packaging.** One tarball per population (`tar --sort=name --mtime=@0 --owner=0 --group=0
   --numeric-owner --format=gnu | bgzip`), because the layout needs a directory and release
   assets are flat. `snpinfo_mult_1kg_hm3` is a flat asset.

## Reproducibility

Byte-identical rebuilds with the pinned env (h5py 3.15, HDF5 1.14.6): two local builds gave the
same `SHA256SUMS`, and `build.sh --verify` rebuilds into a temp dir and diffs against the committed
`SHA256SUMS`. A different HDF5 library version may change the `.hdf5` bytes (not the values).

## Checks done (2026-12-02)

- PRS-CSx (commit above; Python 3.11, NumPy 1.26, SciPy 1.11, h5py 3.10) ran with this
  `--ref_dir`, toy EUR + AFR sumstats over all panel SNPs (half the alleles swapped), a
  validation `.bim`, `--pop=EUR,AFR --chrom=1,19,22 --meta=True --n_iter=200 --n_burnin=100
  --phi=1e-2`: 1,511 / 2,473 / 43,210 SNPs aligned on chr1 / chr19 / chr22, posterior effect files
  for EUR, AFR and META written. chr1 + chr19 took seconds; chr22 (backbone, 43,767 SNPs) about
  3 min for 200 iterations, so fast CI should use `--chrom` with the region chromosomes.
- All coordinates are inside `regions.bed` or at backbone positions (step 1 selects only those).
