# REF_NCBI_GENE_LOC: NCBI GRCh38 gene locations (MAGMA layout), region panel slice

Release: `ref-ncbi-gene-loc-v1`. Rebuild: `conda run --no-capture-output -n nftk-test-data datasets/ref-ncbi-gene-loc/build.sh` (`--verify` rebuilds into a temp dir and diffs against `SHA256SUMS`). Built 2026-12-02 (BUILD_PLAN step 6).

This file is built by us from the NCBI RefSeq annotation. It is **not** MAGMA's `NCBI38.gene.loc` auxiliary file, whose redistribution terms are unclear, but it has the same layout, so MAGMA and the pipelines read it the same way.

## Source

| What | Value |
|---|---|
| File | `GCF_000001405.40_GRCh38.p14_feature_table.txt.gz` (8.6 MB) |
| URL | https://ftp.ncbi.nlm.nih.gov/genomes/all/annotation_releases/9606/GCF_000001405.40-RS_2024_08/GCF_000001405.40_GRCh38.p14_feature_table.txt.gz |
| Release | NCBI RefSeq annotation release GCF_000001405.40-RS_2024_08 (published 2024-08-27), GRCh38.p14 |
| sha256 | `c475b562d0d97a2958ce3968305923e6efaaefff54ffd294bc671eb7d78ed3d1` (md5 `425c916a319bd33482b5b12582e30e7d`, as in the release's `md5checksums.txt`) |
| Licence | NCBI molecular databases are public domain / freely redistributable, with no NCBI restrictions on use (https://www.ncbi.nlm.nih.gov/home/about/policies/). <!-- scrub:allow: public NCBI URL, not a local path --> |
| Panel | `datasets/_common/regions.bed` (R1-R7) and `datasets/_common/backbone_chr22_hm3.bed` |

Why RS_2024_08: it is the frozen RefSeq release closest in time to Ensembl 113 (Oct 2024), which every other dataset here uses. The newest (RS_2026_11) was not chosen, to keep the NCBI and Ensembl gene models from the same period.

## Steps (`build.sh` → `make_gene_loc.py`)

1. Download the feature table once to `datasets/_common/cache/gene_coords/` and check the pinned sha256.
2. Keep rows with `feature = gene`, `class = protein_coding`, `assembly_unit = Primary Assembly`, `seq_type = chromosome` (no alt loci, patches or unplaced scaffolds). MAGMA's own NCBI38 file also lists protein-coding genes only. The script fails if a GeneID has two different primary-assembly placements (none in the panel).
3. **Gene set:** genes whose span overlaps one of R1-R7, or the chr22 backbone span (chr22:15,293,368-50,794,690, first to last backbone SNP). 4 genes cross a region boundary and keep their real coordinates.
4. Write `NCBI38_RS_2024_08.panel.gene.loc`: `GeneID chr start end strand symbol`, tab-separated, no header, 1-based inclusive, sorted by chromosome number, start, end, GeneID.
5. `NCBI38_RS_2024_08.panel.manifest.tsv`: gene counts.

## Contents

| Part | Genes overlapping |
|---|---|
| R1 chr1:55-56 Mb | 3 |
| R2 chr2:20-22 Mb | 10 |
| R3 chr10:112-114 Mb | 12 |
| R4 chr19:11-12 Mb | 31 |
| R5 chr19:44-46 Mb | 69 |
| R6 chr22:36-37 Mb | 15 |
| R7 chr22:43-44 Mb | 14 |
| chr22 backbone span (includes R6, R7) | 439 |
| **Total (distinct)** | **564** protein-coding genes |

Anchor genes present: PCSK9 (255738), APOB (338), TCF7L2 (6934), LDLR (3949), APOE (348), APOL1 (8542), PNPLA3 (80339). GeneIDs and symbols are unique. Size: 22 KB.

## Conventions and caveats

- **Bare chromosome numbers (`22`, not `chr22`)**, an exception to the repo's `chr` convention. MAGMA 1.10 rejects `chr22` ("chromosome code 'chr22' not recognised; skipping gene", then "found no valid genes in file"), so the file follows the tool's own format. Tested: `magma --annotate` with this file and a SNP-location file made from the `core-1kg-hg38-panel-geno-v1` `.bim` (with `chr` stripped, because MAGMA rejects it in the SNP file too) maps 67,884 of 135,665 variants to 544 of the 564 genes.
- Pipelines that feed the core genotype fixture to MAGMA have to strip `chr` from the `.bim` / SNP locations first.
- Determinism: plain text; rebuilds are byte-identical (`SHA256SUMS`).
