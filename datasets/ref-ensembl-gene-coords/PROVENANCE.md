# REF_ENSEMBL_GENE_COORDS: Ensembl 113 gene coordinates, region panel slice

Release: `ref-ensembl-gene-coords-v1`. Rebuild: `conda run --no-capture-output -n nftk-test-data datasets/ref-ensembl-gene-coords/build.sh` (`--verify` rebuilds into a temp dir and diffs against `SHA256SUMS`). Built 2026-12-02 (BUILD_PLAN step 6).

## Source

| What | Value |
|---|---|
| File | `Homo_sapiens.GRCh38.113.gtf.gz` |
| URL | https://ftp.ensembl.org/pub/release-113/gtf/homo_sapiens/Homo_sapiens.GRCh38.113.gtf.gz |
| Release | Ensembl 113 (GENCODE 47), genebuild last updated 2024-07, GRCh38.p14 |
| sha256 | `62f1709b40e083ce9d4cdc64a86b5ffec2c5d5371434bb7095c74dc89079c466` (checked by `build.sh`) |
| Licence | Ensembl places no restrictions on the use or redistribution of its data (https://www.ensembl.org/info/about/legal/disclaimer.html). |
| Panel | `datasets/_common/regions.bed` (R1-R7) and `datasets/_common/backbone_chr22_hm3.bed` |

Why it may be redistributed: Ensembl data are released with no restrictions. This is a subset of the GTF, with chromosome names changed, and tables derived from it.

## Steps (`build.sh` → `make_gene_coords.py`)

1. Use the GTF that `datasets/_common/build_panel.sh` cached (`_common/cache/panel/`), or download it to `_common/cache/gene_coords/`. Check the pinned sha256.
2. Rename chromosomes `N` → `chrN` (`MT` → `chrM`). Keep chr1, chr2, chr10, chr19 and chr22 only.
3. **Gene set:** every `gene` record (all biotypes) whose span overlaps one of R1-R7, or the chr22 backbone span (chr22:15,293,368-50,794,690, first to last backbone SNP). Overlap, not containment: 14 genes cross a region boundary and keep their real Ensembl coordinates, so a few gene ends lie up to a gene length outside `regions.bed`.
4. **Tables** (1-based inclusive, as in the GTF and BioMart; sorted by chromosome number, start, end, gene_id; unversioned `ENSG` IDs):
   - `ensembl113_grch38_panel.genes.tsv`: `gene_id chromosome seq_region_start seq_region_end gene_symbol`. This is the BioMart export layout that SAIGE ExWAS / Gene-Burden PheWAS and ExWAS_Meta_Analysis read as `gene_location_file` (`sep='\s+'`, `index_col='gene_id'`).
   - `ensembl113_grch38_panel.genes.plink_clump.tsv`: the same rows with the header `gene_id chrom start end gene_symbol`, as read by post-GWAS `locus_definition` (`annotation.gene_coords_file`).
   - `gene_symbol` = GTF `gene_name`. 859 genes (mostly lncRNAs) have no name in Ensembl 113; they get their `gene_id` as symbol, because whitespace-split readers need a value in every column.
5. **GTF slice** `ensembl113_grch38_panel.gtf.gz` (+ `.tbi`): every line (gene, transcript, exon, CDS, UTR, codons, Selenocysteine) of the selected genes, with the 5 upstream `#!` header lines. Sorted by chromosome, start, end descending, then GTF order (so a gene line comes before its transcripts and exons), bgzipped, `tabix -p gff`.
6. `ensembl113_grch38_panel.manifest.tsv`: gene counts and the sha256 of the uncompressed GTF slice.

## Contents

| Part | Genes overlapping |
|---|---|
| R1 chr1:55-56 Mb | 22 |
| R2 chr2:20-22 Mb | 65 |
| R3 chr10:112-114 Mb | 54 |
| R4 chr19:11-12 Mb | 66 |
| R5 chr19:44-46 Mb | 134 |
| R6 chr22:36-37 Mb | 53 |
| R7 chr22:43-44 Mb | 31 |
| chr22 backbone span (includes R6, R7) | 1,721 |
| **Total (distinct)** | **2,062** (579 protein-coding) |

Anchor genes present: PCSK9, APOB, TCF7L2, LDLR, APOE, TOMM40, APOC1, APOL1, MYH9, PNPLA3, SAMM50. 106,303 GTF lines. Size: 2.1 MB in all.

## Conventions and caveats

- Chromosome names are `chr`-prefixed (repo convention). Production BioMart exports use bare numbers. SAIGE ExWAS plots go through NEAT-Plots, which strips `chr`. Post-GWAS `locus_definition` (`regions.annotate_nearest_gene`) compares the gene table's `chrom` to an integer `CHR` and would find no nearest gene: that pipeline needs to normalise the prefix (follow-up in `TODO.md`).
- The production files today are release 111 (SAIGE/ExWAS) and release 113 (post-GWAS). This dataset is release 113 only, to match the VEP cache.
- Determinism: plain-text tables and a bgzipped GTF; rebuilds are byte-identical with the same htslib (`SHA256SUMS`). The manifest also records a content hash of the uncompressed GTF.
