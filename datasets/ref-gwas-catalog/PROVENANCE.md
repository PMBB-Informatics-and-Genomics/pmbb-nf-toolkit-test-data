# Provenance: `ref-gwas-catalog` (REF_GWAS_CATALOG)

The **NHGRI-EBI GWAS Catalog associations file**, release **2026-11-19**, in the ontology-annotated layout (the 38-column "v1.0.2" file that `https://www.ebi.ac.uk/gwas/api/search/downloads/associations/v1.0.2` serves, with `MAPPED_TRAIT`, `MAPPED_TRAIT_URI`, `STUDY ACCESSION`, `GENOTYPING TECHNOLOGY`), **sliced to the region panel**: rows whose mapped position is in R1–R7 (`datasets/_common/regions.bed`) or is a chr22 HapMap3 backbone position (`datasets/_common/backbone_chr22_hm3.bed`). GRCh38. BUILD_PLAN step 6.

It replaces the live `wget` of the full catalog (Plink_Clump `download_gwas_catalog`) in CI, and serves the planned post-GWAS replication lookup.

Release: `ref-gwas-catalog-v1`. Rebuild: `conda activate nftk-test-data && datasets/ref-gwas-catalog/build.sh` (about 1 min; downloads the 70 MB upstream zip once into `datasets/_common/cache/gwas-catalog/`). `build.sh --verify` rebuilds into a temp dir and diffs against the committed `SHA256SUMS`.

## Files (prefix `ref_gwas_catalog_panel`)

| File | What |
|---|---|
| `.zip` | One member, `ref_gwas_catalog_panel.tsv`. Same shape as the upstream download (a zip with a single TSV), so code that does `pd.read_table(<downloaded zip>)` reads it unchanged. 2.2 MB. |
| `.tsv.gz` | The same TSV, bgzipped (gzip-compatible). 2.6 MB. |
| `.manifest.tsv` | Row counts per region, source URL, pinned source sha256, sha256 of the uncompressed TSV (also committed as `manifest.tsv`). |
| `SHA256SUMS` | Checksums of the assets above. |

## Contents (v1)

- **35,678 associations** (of 1,206,717 in the release) from 9,868 studies. All 38 upstream columns, upstream header and upstream row order.
- Rows per part (a multi-SNP row counts in each part it touches): R1 1,924; R2 3,870; R3 2,222; R4 2,853; R5 16,843; R6 531; R7 1,613; chr22 backbone 5,822. 31,914 rows have p ≤ 5e-8.
- 30 multi-SNP rows (haplotype / interaction rows, `CHR_ID` like `chr22;chr22`) are kept, as long as **every** position is in the panel; they exercise the "non-numeric CHR_POS" path.
- Key lead SNPs present (rows): PCSK9 rs11591147 (823), TCF7L2 rs7903146 (352), APOE rs429358 (1,429) and rs7412 (1,185), APOB rs693 (146), APOL1 G1 rs73885319 (29) and G2 rs60910145 (11), PNPLA3 rs738409 (473).
- **One change from upstream:** `CHR_ID` is `chr`-prefixed (`22` → `chr22`, `22;22` → `chr22;chr22`), per the repo convention. `CHR_POS` and every other column are unchanged. Code that strips `chr` (the Plink_Clump lookup does `CHR_ID.str.replace('chr', '')`) reads both.
- Checked 2026-12-02: the Plink_Clump `split_gwas_catalog_rows.py` script runs on the `.zip` (35,678 rows in, 31,914 after the p ≤ 5e-8 filter, 35,838 after splitting multi-trait rows).
- Size: 4.8 MB for all assets.

## Source

| Source | URL | Version | Licence | Used for |
|---|---|---|---|---|
| NHGRI-EBI GWAS Catalog, all associations with ontology annotations | `https://ftp.ebi.ac.uk/pub/databases/gwas/releases/2026/11/19/gwas-catalog-associations_ontology-annotated-full.zip` (member `gwas-catalog-download-associations-alt-full.tsv`) | release 2026-11-19; zip sha256 `9267a9bf22809a2bffd8c630438625bb699a85203262d7cdf32d7cbc1c655f93` (checked by `build.sh`) | EMBL-EBI Terms of Use (not CC0, see below) | all rows |
| Region panel | `datasets/_common/regions.bed`, `datasets/_common/backbone_chr22_hm3.bed` (see `datasets/_common/PROVENANCE.md`) | panel v1 | (this repo) | the slice |

**Licence and why redistribution is allowed.** The GWAS Catalog licensing page (`https://www.ebi.ac.uk/gwas/docs/about`, checked 2026-12-02) says: "The NHGRI-EBI GWAS Catalog and all its contents are available under the general Terms of Use for EMBL-EBI Services. Summary statistics are made available under CC0 unless otherwise stated." So the curated **associations file is under the EMBL-EBI Terms of Use, not CC0** (CC0 covers the full summary statistics). The Terms of Use (`https://www.ebi.ac.uk/about/terms-of-use/`) say "EMBL-EBI itself places no additional restrictions on the use or redistribution of the data available via its Data Resources and Tools other than those provided by the original data owners" and ask for attribution. The file holds curated, published association results (no individual-level data). No account is needed to download it. Redistributing a subset with attribution is allowed.

**Attribution (cite when you use this data):** Cerezo M, et al. The NHGRI-EBI GWAS Catalog: standards for reusability, sustainability and diversity. *Nucleic Acids Res.* 2025;53(D1):D998–D1005. NHGRI-EBI GWAS Catalog, `https://www.ebi.ac.uk/gwas/`, release 2026-11-19.

Nothing is derived from PMBB.

## Steps (`build.sh`)

1. Download the pinned zip into `datasets/_common/cache/gwas-catalog/` if missing; check its sha256 against the pinned value (fails if EBI ever changes the file).
2. `scripts/slice_catalog.py` (python `-I`) streams the TSV out of the zip. A row is kept when `CHR_ID`/`CHR_POS` are present, have the same number of entries (separators `;` and ` x `), and **every** position is either inside an R1–R7 region (BED start < POS ≤ end) or equals a backbone position on chr22. Rows with no mapped position or the wrong number of fields are dropped. `CHR_ID` gets a `chr` prefix. Writes the TSV and the per-region counts.
3. `scripts/zip_tsv.py` (python `-I`) writes the `.zip`: one deflated member (level 9), fixed timestamp 1980-01-01, mode 0644. `bgzip -c` writes the `.tsv.gz`.
4. `manifest.tsv` (counts, source pins, `tsv_content_sha256`) and `SHA256SUMS`.

**Determinism:** no random steps. Byte-identical across rebuilds (checked 2026-12-02 with `--verify`; python 3 `zipfile`/zlib, htslib `bgzip` from `environment.yml`). A different zlib version could change the bytes of the `.zip`/`.tsv.gz` but not the content; `tsv_content_sha256` in the manifest checks the content.

## Not included (and why)

- Rows outside the panel, rows with no mapped position (unmapped/merged rsIDs), and multi-SNP rows with any position outside the panel: keeps every coordinate inside the panel, as the repo requires.
- Other chr22 associations not at a backbone position (about 7,600 more rows, ~5 MB uncompressed): the backbone is a set of HapMap3 SNPs, not a chr22 window. Lookups by region (`MIN_POS`–`MAX_POS`) around a backbone clump still find catalog rows at nearby backbone SNPs.
- The 34-column non-ontology associations file, the studies and ancestry files, and the EFO trait mappings: no pipeline in `inventory/usage.csv` reads them.

## Using it in a pipeline

```bash
gh release download ref-gwas-catalog-v1 --repo PMBB-Informatics-and-Genomics/pmbb-nf-toolkit-test-data \
    --pattern 'ref_gwas_catalog_panel.zip' --dir test_data/
```

Point the catalog lookup at `test_data/ref_gwas_catalog_panel.zip` instead of downloading the full catalog (Plink_Clump needs a param for this; see `TODO.md`). Example `traits_of_interest` that hit the panel: `LDL cholesterol`, `type 2 diabetes`, `Alzheimer disease`, `triglyceride measurement` (`MAPPED_TRAIT` values).
