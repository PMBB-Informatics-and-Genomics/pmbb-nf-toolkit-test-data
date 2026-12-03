# Provenance: `syn-postgwas-gene-lists` (SYN_POSTGWAS_GENE_LISTS)

Synthetic gene-level results, shaped like the post-GWAS MAGMA, TWAS and SMR module outputs, over the region panel's protein-coding genes. The signal is planted in known genes that overlap known `REF_MSIGDB` sets. Inputs for post-GWAS `pathway_enrichment`, `reporting` and `single_cell_scdrs` (scDRS gene-set and z-score files). BUILD_PLAN step 6.

Release: `syn-postgwas-gene-lists-v1`. Rebuild: `conda run --no-capture-output -n nftk-test-data datasets/syn-postgwas-gene-lists/build.sh` (seconds). `--verify` rebuilds into a temp dir and diffs against `SHA256SUMS`. Built 2026-12-02.

## Sources

| What | Value |
|---|---|
| Gene universe and gene sets | `ref-msigdb` (rebuilt in a temp dir by `datasets/ref-msigdb/build.sh --out`; the build fails unless its `SHA256SUMS` equals the committed `ref-msigdb/SHA256SUMS`, i.e. release `ref-msigdb-v1`) |
| Anchor genes | `datasets/_common/regions.bed` column 5 |
| Values | generated (seeded); licence: ours, no third-party content beyond gene IDs/symbols (Ensembl 113, no restrictions; NCBI Entrez IDs, public domain) |

## Steps (`build.sh` → `scripts/make_lists.py`, run with `python3 -I`)

1. Universe = `ref-msigdb` panel genes with a symbol and an Entrez ID: 154 genes.
2. **Signal genes** (14) = panel members of `REACTOME_PLASMA_LIPOPROTEIN_ASSEMBLY_REMODELING_AND_CLEARANCE` (ANGPTL8, APOB, APOC1, APOC2, APOC4, APOE, LDLR, PCSK9) + the anchor genes (TCF7L2, TOMM40, APOL1, MYH9, PNPLA3, SAMM50).
3. `random.Random("nftk-postgwas-v1")` (Python's string seeding and `random()`/`gauss()`/`uniform()` are stable across versions):
   - MAGMA: every universe gene. Signal genes z ~ U(4.5, 8), others N(0,1) redrawn until |z| < 3; P = one-sided upper tail, as MAGMA reports.
   - TWAS: 9 planted genes + ~60 % of the rest (genes "with a model"); planted |z| ~ U(4.5, 8) with random sign; two-sided P.
   - SMR: 8 planted genes + ~30 % of the rest; as TWAS.
   - `nominated` = P < 0.05 / genes tested (Bonferroni). The build fails unless the nominated genes are exactly the planted genes in each method.
4. scDRS: gene-set file with the top 20 MAGMA genes (`SYMBOL:z` weights), and the MAGMA z-score table for `scdrs munge-gs`.
5. Overlap of the union of nominated genes with every `ref-msigdb` set; the build fails if any `NFTK_NULL_*` set overlaps it.
6. `SHA256SUMS` (sorted relative paths, from inside `out/`).

## Files (prefix `nftk_postgwas`)

| File | What |
|---|---|
| `.magma.genes.out` | MAGMA `--gene-results` layout: `GENE`(Entrez) `CHR`(numeric, as MAGMA writes it) `START STOP NSNPS NPARAM N ZSTAT P`. NSNPS/NPARAM are made up from gene length; N = 500. 154 genes, 14 nominated. |
| `.magma.genes.tsv`, `.twas.genes.tsv`, `.smr.genes.tsv` | `ensembl_gene_id gene_symbol entrez_id chrom start end zscore pvalue nominated method` (chr-prefixed, Ensembl 113, 1-based). TWAS 96 genes / 9 nominated; SMR 56 / 8. |
| `.scdrs.gs` | `TRAIT GENESET`, trait `nftk_magma` |
| `.scdrs.zscore.tsv` | `GENE nftk_magma` |
| `.pathway_overlap.tsv` | `collection set_name n_genes n_nominated nominated_genes` for all 187 `ref-msigdb` sets (merged collections listed again) |
| `.truth.tsv` | expected results: which method nominates each signal gene; signal set and `BIOCARTA_NFTK_SYNTH_01` enriched; `NFTK_NULL_*` no overlap |

8 files + `SHA256SUMS`, 56 KB.

## Caveats

- These are not real chained outputs. Per the inventory recipe, they should later be replaced or added to by real MAGMA/TWAS/SMR runs on the core fixtures.
- The column layouts follow MAGMA's `.genes.out` and a generic `genes.tsv`. The post-GWAS repo's modules are still scaffolds, so their readers may need a column rename once they are written.
