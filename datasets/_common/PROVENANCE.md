# Provenance: shared region panel and sample list (`datasets/_common/`)

BUILD_PLAN step 1, decision D1. These are small text files committed to git (not release assets). Every dataset slices with them so that all fixtures overlap and pipelines chain.

| File | What | Rows |
|---|---|---|
| `regions.bed` | The 7 panel regions R1–R7: whole 1 Mb VEP cache bins, GRCh38, `chr`-prefixed, BED 0-based half-open. Columns: chrom, start, end, region ID, anchor genes (`;`-separated) | 7 (11 Mb) |
| `backbone_chr22_hm3.bed` | chr22 HapMap3 backbone: every biallelic PASS SNP in the Broad HapMap 3.3 hg38 VCF on chr22. Columns: chrom, start (POS-1), end (POS), rsID | 47,553 |
| `samples.tsv` | 500 unrelated 1000 Genomes 30x samples, 100 per superpopulation (50 male + 50 female). Columns: sample, population, superpopulation, sex (`male`/`female`) | 500 |
| `panel_checks.md` | Output of the D1 checks (`build_panel.sh --check`) | — |

Rebuild: `conda activate nftk-test-data && datasets/_common/build_panel.sh` (add `--check` to rerun the D1 checks, `--verify` to rebuild into a temp dir and `cmp` against the committed files). Outputs are sorted plain text and byte-identical across rebuilds (verified 2026-12-02). Downloads are cached in `datasets/_common/cache/panel/` (gitignored).

## Sources

| Source | URL | Version / date | Licence | Used for |
|---|---|---|---|---|
| 1000 Genomes 30x (NYGC) sample pedigree + populations | `http://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/20130606_g1k_3202_samples_ped_population.txt` | file dated 2020-05-25 | IGSR: open, no embargo, redistribution allowed | `samples.tsv` (population, superpopulation, sex) |
| 1000 Genomes phase 3 unrelated sample panel | `http://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/integrated_call_samples_v3.20130502.ALL.panel` | 20130502 | IGSR: open | the 2,504 unrelated samples |
| 1000 Genomes 30x phased panel (header only, + region counts for `--check`) | `http://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20220422_3202_phased_SNV_INDEL_SV/1kGP_high_coverage_Illumina.chr{N}.filtered.SNV_INDEL_SV_phased_panel.vcf.gz` | 20220422 | IGSR: open | check that every chosen sample is in the phased VCF; indel / multiallelic counts |
| HapMap 3.3, GRCh38 (Broad GATK resource bundle) | `https://storage.googleapis.com/gcp-public-data--broad-references/hg38/v0/hapmap_3.3.hg38.vcf.gz` (remote tabix, chr22 only) | file dated 2019-12-06 | HapMap data are public (International HapMap Project, no restrictions); Broad public bucket | `backbone_chr22_hm3.bed` |
| Ensembl GTF | `https://ftp.ensembl.org/pub/release-113/gtf/homo_sapiens/Homo_sapiens.GRCh38.113.gtf.gz` | release 113 | Ensembl: no restrictions | `--check` only: protein-coding genes, anchor coordinates |
| ClinVar VCF (GRCh38) | `https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/archive_2.0/2026/clinvar_20261122.vcf.gz` (remote tabix, panel only) | 2026-11-22 | NCBI: public domain | `--check` only: P/LP counts |
| NHGRI-EBI GWAS Catalog associations | `https://ftp.ebi.ac.uk/pub/databases/gwas/releases/2026/11/19/gwas-catalog-associations-full.zip` | release 2026-11-19 | EMBL-EBI terms of use | `--check` only: p < 5e-8 associations |
| GTEx v8 significant eGenes (GTEx portal API) | `https://gtexportal.org/api/v2/association/egene?datasetId=gtex_v8&tissueSiteDetailId={Whole_Blood,Liver}` | GTEx v8 | GTEx open-access | `--check` only: proxy for PredictDB MASHR model genes (Zenodo blocked; see DECISIONS.md D1.6) |

Only `samples.tsv` and `backbone_chr22_hm3.bed` contain derived upstream content (sample IDs, population labels, sex, HapMap rsIDs and positions); both sources allow redistribution. The ClinVar, GWAS Catalog, Ensembl and GTEx files are used only to compute the check numbers in `panel_checks.md`.

## Steps

1. `regions.bed`: written from the table in `build_panel.sh` (no download). Anchor gene coordinates were checked against Ensembl 113 (see DECISIONS.md).
2. `backbone_chr22_hm3.bed`: `bcftools view -r chr22` on the remote HapMap 3.3 hg38 VCF → `bcftools view -f PASS -m2 -M2 -v snps` → `bcftools query -f '%CHROM\t%POS0\t%END\t%ID\n'` → `sort -k1,1 -k2,2n -k4,4 -u`. No MAF filter here: the genotype build applies its own filters after intersecting with 1000G.
3. `samples.tsv`: `scripts/select_samples.py` takes the 2,504 phase-3 unrelated samples (drops any whose parent is also in the set: none), and per superpopulation × sex ranks samples by `sha256("nftk-panel-v1:<sample>")` and keeps the first 50. No RNG library, so the choice does not depend on numpy/python versions. Sorted by superpopulation, population, sample. Then checks that all 500 are in the 30x phased VCF header.
4. `--check`: slices ClinVar and the 1000G 30x VCFs to the panel with remote tabix (1000G restricted to the 500 samples, records with AC > 0), downloads the GTF, GWAS Catalog and GTEx eGene lists, and runs `scripts/panel_checks.py` (python `-I`) → `panel_checks.md`. Exits non-zero if any D1 check fails.
