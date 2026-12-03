# Provenance: `syn-saige-group-files` (SYN_SAIGE_GROUP_FILES)

SAIGE gene-based group files for the region panel genes. The variant IDs match the core genotype fixture (`core-1kg-hg38-panel-geno-v1`), and the regions are Ensembl 113 gene IDs. Replaces the toy `GENE1 var rs1 …` files in `pmbb-nf-toolkit-saige-family-dev/test_data`, for SAIGE ExWAS, SAIGE Gene-Burden PheWAS and ExWAS_Meta_Analysis. BUILD_PLAN step 6.

Release: `syn-saige-group-files-v1`. Rebuild: `conda run --no-capture-output -n nftk-test-data datasets/syn-saige-group-files/build.sh` (about 1 min once cached; about 330 MB of Ensembl downloads the first time). `--verify` rebuilds into a temp dir and diffs against `SHA256SUMS`. Built 2026-12-02.

## Sources

| What | Value |
|---|---|
| Gene models | Ensembl 113 GFF3 per chromosome, `https://ftp.ensembl.org/pub/release-113/gff3/homo_sapiens/Homo_sapiens.GRCh38.113.chromosome.{1,2,10,19,22}.gff3.gz` |
| Reference | Ensembl 113 DNA, `https://ftp.ensembl.org/pub/release-113/fasta/homo_sapiens/dna/Homo_sapiens.GRCh38.dna.chromosome.{1,2,10,19,22}.fa.gz` (only used for `bcftools csq`; not shipped) |
| Licence | Ensembl: no restrictions on use or redistribution |
| Variants | `core_1kg_hg38_panel.pvar` from `core-1kg-hg38-panel-geno-v1`: the local `datasets/core-1kg-hg38-panel-geno/out/` copy if its sha256 matches that dataset's `SHA256SUMS`, otherwise downloaded from the release |
| Panel | `datasets/_common/regions.bed` R1-R7 |
| Tools | bcftools / samtools / htslib 1.25, Python 3.12 (stdlib only) |

All 10 Ensembl files are sha256-pinned in `build.sh` and cached in `datasets/_common/cache/saige-group-files/raw/`.

**Why redistribution is allowed:** the group files hold only Ensembl 113 gene IDs, variant IDs of the public 1000 Genomes core fixture and consequence labels computed here by `bcftools csq` from Ensembl gene models (Ensembl: no restrictions). No genotypes are shipped, and nothing is derived from PMBB.

## Steps (`build.sh`, `scripts/canonical_gff.py`, `scripts/make_groups.py`; Python run with `-I`)

1. Concatenate the five chromosomes into one `chr`-prefixed bgzipped FASTA, then `samtools faidx` it (cached).
2. `canonical_gff.py`: keep the `protein_coding` genes that overlap R1-R7, plus each gene's single `Ensembl_canonical` protein-coding transcript and that transcript's exon/CDS/UTR rows. Seqids get the `chr` prefix. This gives 159 candidate genes.
3. Turn the core `.pvar` variants inside R1-R7 into a sites-only VCF. Run `bcftools csq -l` (local consequences only, no haplotype-aware calling) against the canonical GFF3.
4. `make_groups.py`: for each gene, give each variant its most severe class:
   - `pLoF`: stop_gained, frameshift, splice_acceptor, splice_donor, start_lost
   - `missense`: missense, inframe_insertion/deletion/altering, stop_lost
   - `synonymous`: synonymous

   Variants with only other consequences (intron, UTR, …) are dropped. Genes left with no variants are dropped.
5. Check: every group-file variant ID is a core genotype ID. Then write `SHA256SUMS` (sorted relative paths, from inside `out/`).

## Files (prefix `syn_saige_group`)

| File | What |
|---|---|
| `.chr{1,2,10,19,22}.txt` | SAIGE group files. Two space-separated lines per gene: `<ENSG> var <id> …` and `<ENSG> anno <class> …`. Genes are in start order and variants in position order. IDs are `chrN:pos:ref:alt`, as in the core `.bim/.pvar/.bgen`. Pipeline params: `group_file_prefix = <dir>/syn_saige_group.chr`, `chromosome_list = ["1","2","10","19","22"]`. The pipeline appends `<chr>.txt`. |
| `.genes.tsv` | `gene_id gene_symbol chrom start end region canonical_transcript n_var n_pLoF n_missense n_synonymous` |
| `.variants.tsv` | `variant_id chrom pos gene_id gene_symbol annotation csq_consequence` (one row per gene × variant) |
| `.gene_list.txt` | comma-separated ENSG IDs of one anchor gene per region (PCSK9, APOB, TCF7L2, LDLR, APOE, APOL1, PNPLA3), for the Gene-Burden PheWAS `gene_list_file` |

Contents: 147 genes (R1 3, R2 10, R3 12, R4 30, R5 68, R6 13, R7 11), 1,355 gene × variant rows (17 pLoF, 696 missense, 642 synonymous). All 147 region names are present in `ref-ensembl-gene-coords` `ensembl113_grch38_panel.genes.tsv`. Known variants land where expected, e.g. PCSK9 `chr1:55063542:C:A` pLoF (stop_gained), APOE ε2/ε4 `chr19:44908684:T:C` / `chr19:44908822:C:T` missense, APOL1 G1/G2 missense, and PNPLA3 I148M `chr22:43928847:C:G` missense. Size: 165 KB.

## Use with SAIGE

- Annotation labels are `pLoF`, `missense` and `synonymous`. Production configs ask for `pLoF,damaging_missense,other_missense,synonymous,…` (VEP/BRAVA masks). CI configs should set `grouptest_annotation = "pLoF,missense,synonymous,pLoF;missense"`. Labels that no variant has would give empty masks.
- Smoke-tested on 2026-12-02 with `wzhou88/saige:1.3.6`: step 1 (quantitative null, `--LOCO=FALSE`) on the core PLINK fileset, then step 2 set tests on chr1, chr19 and chr22 with `--annotation_in_groupTest=pLoF,missense,synonymous,pLoF:missense --maxMAF_in_groupTest=0.01,0.5`. All exited 0 with set-based results for every gene.
- SAIGE step 1 rejects a `.bim` with `chr`-prefixed chromosome names ("chromosome column in plink bim file is no numeric"). The smoke test used a copy of the core `.bim` with the prefix removed. Variant IDs (`chrN:…`) are unaffected, so the group files work either way.

## Caveats

- `bcftools csq` stands in for VEP + LOFTEE + missense predictors: no LoF filtering and no damaging/other missense split. Real VEP group files are SYN_VEP_GROUP_FILES_CHR22 (VEP pipeline output).
- Classes come only from the canonical transcript. Multiallelic sites are split into one record per ALT, as in the core fixture. All MAFs are included, so use `maxMAF_in_groupTest` to pick rare variants.
