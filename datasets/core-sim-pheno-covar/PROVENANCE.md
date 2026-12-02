# Provenance: `core-sim-pheno-covar` (CORE_SIM_PHENO_COVAR)

Simulated phenotypes, covariates and exposures for the 500 samples of the core genotype fixture (`core-1kg-hg38-panel-geno-v1`), with **planted causal variants in the region panel** and a `truth.tsv` of every planted effect. This is the `data_csv` input of Plink_2.0_GWAS and the SAIGE family (GWAS, GATE, ExWAS, gene-burden / single-variant / exposure PheWAS). Cohort tables, related and random sample lists are in the companion release `syn-cohort-tables-v1` (`kg_panel.*`). BUILD_PLAN step 4.

Release: `core-sim-pheno-covar-v1`. Rebuild: `conda activate nftk-test-data && datasets/core-sim-pheno-covar/build.sh` (about 5 s). `build.sh --verify` rebuilds into a temp dir and diffs against the committed `SHA256SUMS`. Rebuilds are byte-identical.

## Files

| File | What |
|---|---|
| `core_sim_pheno_covar.csv` | One row per sample (500, `samples.tsv` order), comma-separated, missing = `NA`. Columns: `IID, SEX, AGE, PC1..PC10, y_quant, y_quant_null, y_binary, y_binary_female, surv_event, surv_time_days, exp_bin, exp_cont`. |
| `core_sim_pheno_covar.columns.tsv` | Data dictionary: column, role (id / covariate / phenotype / exposure), type, description. |
| `truth.tsv` | Every planted term: trait, term, term_type (`variant`, `burden_variant`, `covariate`, `exposure`, `parameter`), variant ID, rsID, gene, region, effect allele (always ALT), effect, scale, effect-allele frequency overall and per superpopulation, effect-allele count, note. |
| `sex_specific_phenos.txt` | `y_binary_female`, for `sex_specific_pheno_file`. |
| `core_sim_pheno_covar.manifest.tsv` | Counts (cases, events, missing), variance fractions of `y_quant`, and the association check below. Also committed as `manifest.tsv`. |
| `SHA256SUMS` | Checksums of every asset above. |

Typical config: `id_col = "IID"`, `data_csv = core_sim_pheno_covar.csv`, `cohort_sets = kg_panel.cohorts.csv`, `cat_covars = ["SEX"]`, `cont_covars = ["AGE", "PC1", "PC2", "PC3", "PC4"]`, `sex_strat_cont_covars = ["AGE", "PC1", …]` (no SEX), `bin_pheno_list = ["y_binary", "y_binary_female"]`, `quant_pheno_list = ["y_quant", "y_quant_null"]`, `survival_pheno_list = ["surv_event"]`, `event_time_col = "surv_time_days"`, `bin_exposure_list = ["exp_bin"]`, `cont_exposure_list = ["exp_cont"]`, `sex_specific_pheno_file = sex_specific_phenos.txt`, genotypes `core_1kg_hg38_panel` (variant IDs `chr:pos:ref:alt`).

## The model

Genetic terms are per ALT allele. Causal variants (all in the core fixture, inside `regions.bed`):

| Key | Variant | rsID | Gene / region | ALT count (of 1,000) |
|---|---|---|---|---|
| APOE_e4 | `chr19:44908684:T:C` | rs429358 | APOE, R5 (common) | 129 |
| APOE_e2 | `chr19:44908822:C:T` | rs7412 | APOE, R5 | 62 |
| TCF7L2 | `chr10:112998590:C:T` | rs7903146 | TCF7L2, R3 (non-coding) | 223 |
| PNPLA3 | `chr22:43928847:C:G` | rs738409 | PNPLA3, R7 (I148M) | 307 |
| APOL1_G1 | `chr22:36265860:A:G` | rs73885319 | APOL1, R6 (**AFR only**: 56 of 200 AFR alleles, 0 elsewhere) | 56 |
| LDLR_burden | 7 rare variants (minor allele count ≤ 9, i.e. MAF < 1%) at the Ensembl 113 canonical LDLR CDS (ENST00000558518, 18 CDS exons) ± 10 bp: `chr19:11100245:C:T`, `11107523:C:T`, `11110648:G:A`, `11111506:T:C`, `11111620:G:A`, `11120527:G:A`, `11128054:C:T` | – | LDLR, R4 (rare burden) | 36 alleles, 32 carriers |

The burden term is the summed ALT count of those 7 variants, all with the same effect. Their consequences were not annotated here (VEP is a separate dataset). Three are in the CDS, and four are intronic within 10 bp of an exon (splice region). A VEP-based LoF+missense mask will therefore include a subset of them. Compare against `truth.tsv`, which lists each one.

| Trait | Model (all noise terms N(0,1)) |
|---|---|
| `y_quant` | 0.8·APOE_e4 + 0.35·PNPLA3 + 1.0·APOL1_G1 + 1.5·LDLR_burden + 0.02·(AGE−50) + 0.25·female + 0.3·z(exp_cont) + 0.4·z(PC1) + e. The PC1 term is ancestry-correlated "environment": a GWAS without PCs is inflated. |
| `y_quant_null` | e only (calibration / QQ). |
| `y_binary` | liability = 0.7·TCF7L2 + 0.4·APOE_e4 + 0.6·exp_bin(true) + 0.03·(AGE−50) + 0.3·male + e; the top 30% (150) are cases. |
| `y_binary_female` | females only, NA for males: liability = 1.2·APOE_e2 + 0.03·(AGE−50) + e; the top 30% of females (75) are cases. |
| `surv_event`, `surv_time_days` | Weibull proportional hazards, shape 1.5, baseline median 10 years, η = 0.6·PNPLA3 + 0.5·APOE_e4 + 0.03·(AGE−50). Censoring = min(Uniform(1, 15) years, 12 years). Time = ceil(days), ≥ 1. 253 events. |
| `exp_bin` | Bernoulli(0.3). The observed column is `NA` for 25 samples, but the true value still drives `y_binary`. |
| `exp_cont` | N(0,1), 4 decimals; drives `y_quant`. |
| `AGE` | Uniform(20, 80), 1 decimal. The written value is the value used. |
| `SEX` | from `samples.tsv`, 1 = male, 2 = female (as in the `.psam`). |
| `PC1..PC10` | `plink2 --pca 10` on the chr22 HapMap3 backbone SNPs outside R6/R7, MAF ≥ 0.05, `--indep-pairwise 500kb 0.2` (2,889 SNPs), all 500 samples. Each PC's sign is flipped so its third moment is positive; 6 decimals. |

**Randomness:** a single `numpy.random.RandomState(20261202)` (the legacy generator, whose streams numpy keeps frozen across versions), drawn in this order: AGE, exp_cont, exp_bin, the exp_bin NA positions (`choice`), y_quant noise, y_quant_null noise, y_binary noise, y_binary_female noise, survival U, censoring U. Case status comes from ranking the liability (ties broken by sample order), so it doesn't depend on a threshold value.

## Association check (in the manifest)

`build.sh` runs `plink2 --glm` (covariates AGE, female, PC1–4, variance-standardised; firth-fallback) on the planted single variants, plus an OLS burden test in numpy. Results for v1 (ALT-allele beta or OR):

| Trait | Term | Estimate | p |
|---|---|---|---|
| y_quant | APOE_e4 | β 0.65 | 1.9e-9 |
| y_quant | PNPLA3 | β 0.49 | 2.4e-8 |
| y_quant | APOL1_G1 (AFR only) | β 1.01 | 4.3e-8 |
| y_quant | LDLR burden (32 carriers) | β 1.02 | 3.4e-8 |
| y_binary | TCF7L2 | OR 2.68 | 1.4e-7 |
| y_binary | APOE_e4 | OR 1.92 | 2.6e-3 |
| y_binary_female | APOE_e2 | OR 10.8 | 1.5e-7 |
| y_quant_null | APOE_e4 (null) | β 0.03 | 0.71 |

With N = 500, test on direction and on p < 1e-5 for the y_quant terms and the TCF7L2 / APOE_e2 binary terms, not on exact values. Survival effects are not checked (there is no Cox model in the build env).

## Sources

| Source | URL / location | Version | Licence | Used for |
|---|---|---|---|---|
| Core genotype fixture | release `core-1kg-hg38-panel-geno-v1` of this repo (`core_1kg_hg38_panel.{pgen,pvar,psam}`). It is taken from `datasets/core-1kg-hg38-panel-geno/out/` if built, else downloaded with `gh release download`, and always checked against `datasets/core-1kg-hg38-panel-geno/SHA256SUMS`. | v1 | 1000 Genomes / IGSR open data | genotypes of causal variants, PCs |
| `datasets/_common/samples.tsv`, `regions.bed`, `backbone_chr22_hm3.bed` | this repo | panel v1 | IGSR open / HapMap public | sex, sample order, PCA SNP set |
| Ensembl GTF | `https://ftp.ensembl.org/pub/release-113/gtf/homo_sapiens/Homo_sapiens.GRCh38.113.gtf.gz` (read from `datasets/_common/cache/panel/` if cached, else streamed; only the LDLR canonical CDS lines are kept, in `datasets/_common/cache/core-sim-pheno-covar/`) | release 113 | Ensembl: no restrictions | LDLR CDS coordinates |

**Why redistribution is allowed:** every phenotype, covariate and exposure value is simulated by our own seeded script. The only real data are public 1000 Genomes sample IDs and sex (IGSR open data). Nothing is derived from PMBB.
