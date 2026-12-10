# One dict per dataset. pipelines / n_pipelines are computed from usage rows.
D = []
def d(**k): D.append(k)

# ======================= CORE SHARED FIXTURES (proposed) =======================
d(dataset_id="CORE_1KG_HG38_PANEL_GENO", name="1000G 30x hg38 region-panel multi-ancestry genotype fixture",
  description="Shared core fixture: 500 unrelated 1000G 30x samples (100 each AFR/AMR/EAS/EUR/SAS, 50 M/50 F; datasets/_common/samples.tsv) x the region panel R1-R7 (SNVs + indels, MAC>=3, split multiallelics kept as biallelic records) + the chr22 HapMap3 backbone (SNPs, MAF>=1%). 135,665 variants, phased, IDs chr:pos:ref:alt. Shipped as bed/bim/fam, pgen/pvar/psam, bgen 1.2 (8-bit, REF first) + bgi + sample, and a GT+DS VCF so SAIGE and PrediXcan can use it. Also split per ancestry as {ANC}/{ANC}.chr{N}.snp.biallelic.dedup.* (tarball) to match the post-GWAS layout. Serves as the LD reference for clump, LDSC, MAGMA, SMR, MR, MESuSiE and Popcorn",
  data_category="genotypes", file_formats="bed/bim/fam; pgen/pvar/psam; bgen+bgi+sample; vcf.gz (GT+DS); tar.gz of per-superpop bfiles", genome_build="GRCh38", ancestries="AFR;AMR;EAS;EUR;SAS",
  current_status="exists in repo", current_location="release core-1kg-hg38-panel-geno-v1",
  strategy="public subset", source_url="http://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20220422_3202_phased_SNV_INDEL_SV/ (NYGC 30x phased panel); https://storage.googleapis.com/gcp-public-data--broad-references/hg38/v0/hapmap_3.3.hg38.vcf.gz (backbone allele check)",
  license="IGSR open (no embargo); redistribution OK", redistributable="yes",
  full_size_approx="30x phased panel ~ 30 GB (chr22 446 MB)", test_size_approx="83 MB (all formats + per-superpop split)",
  storage="shared test-data repo release asset", ci_tier="core",
  build_recipe="datasets/core-1kg-hg38-panel-geno/build.sh: from the shared subset (datasets/_common/fetch_1kg_panel.sh) drop symbolic SVs; R1-R7 MAC>=3; backbone = HapMap3 REF/ALT-matched SNPs MAF>=0.01; IDs chr:pos:ref:alt; plink2 -> pgen, bed, bgen-1.2 ref-first (+bgenix index), VCF GT+DS; per-superpop SNP-only single-record-position bfiles per chromosome; SHA256SUMS (byte-identical rebuild, --verify)",
  feasibility="high", blocker="n", notes="Highest-leverage item: about 20 modules can use it. Decision D3 (docs/DECISIONS.md). Singletons/doubletons in R1-R7 dropped for the 100 MB size budget (PCSK9 Y142X, AC 1, is not in the fixture; C679X AC 4 and R46L AC 5 are). No per-chromosome split of the all-sample files (one plink2 --chr call)", verified="y")

d(dataset_id="CORE_SIM_PHENO_COVAR", name="Simulated phenotypes/covariates for the 1KG fixture",
  description="Simulated phenotypes/covariates for the 500 CORE_1KG_HG38_PANEL_GENO samples: SEX (from samples.tsv), AGE, PC1-10 (plink2 --pca on the chr22 backbone), y_quant, y_quant_null, y_binary, y_binary_female (sex-specific), surv_event + surv_time_days (Weibull PH), exposures exp_bin + exp_cont. Planted causal variants: APOE e4 (R5, common), rare LDLR burden (R4, 7 variants), APOL1 G1 (R6, AFR-only), PNPLA3 I148M (R7), TCF7L2 rs7903146 (R3), APOE e2 (female-only trait). Ships truth.tsv, a data dictionary and sex_specific_phenos.txt. Cohort 0/1 tables, related list and random sample list are in SYN_COHORT_TABLES (kg_panel.*)",
  data_category="phenotypes/covariates", file_formats="csv; tsv; txt", genome_build="n/a", ancestries="AFR;AMR;EAS;EUR;SAS",
  current_status="exists in repo", current_location="release core-sim-pheno-covar-v1", strategy="synthetic", source_url="(generated)", license="ours", redistributable="yes",
  full_size_approx="<1 MB", test_size_approx="86 KB (5 files)", storage="shared test-data repo release asset", ci_tier="core",
  build_recipe="datasets/core-sim-pheno-covar/build.sh + simulate.py: genotypes from release core-1kg-hg38-panel-geno-v1 (sha-checked); PCs = plink2 --pca 10 on backbone SNPs outside R6/R7, MAF>=0.05, --indep-pairwise 500kb 0.2; LDLR burden = MAC<=9 variants in the Ensembl 113 canonical CDS +/-10 bp; numpy legacy RandomState(20261202); liability threshold (top 30%) for binary; Weibull PH for survival; plink2 --glm + OLS burden check in the manifest; byte-identical rebuild (--verify)",
  feasibility="high", blocker="n", notes="Decision D6 (simulated phenotypes). Replaces every PMBB data_csv default. With N=500, assert direction and p<1e-5 (v1: every y_quant planted term p<5e-8; TCF7L2 for y_binary p=1.4e-7; APOE e2 for y_binary_female p=1.5e-7; null p=0.71), not exact values. Use with syn-cohort-tables-v1 kg_panel.cohorts.csv", verified="n/a")

d(dataset_id="CORE_SIM_SUMSTATS_PANEL", name="Simulated panel GWAS sumstats with planted signals and known h2/rg (EUR/AFR/EAS, GWAS-SSF)",
  description="4 traits (qt1, qt2 quantitative; bt1, bt2 binary) x 3 ancestries (EUR N=50k, AFR N=20k, EAS N=30k), simulated from the core fixture LD on the region panel + chr22 backbone. GWAS-SSF columns (I/O standard v0): chromosome (no chr), base_pair_location, effect_allele, other_allele, beta, standard_error, effect_allele_frequency, p_value, variant_id (chrN:POS:REF:ALT), n, rsid (+n_cases, n_controls). Truth tables: h2, rg, cross-ancestry correlation, planted variants (APOE, PCSK9, PNPLA3, TCF7L2, APOL1 G1/G2), all causal effects, causal effect qt1->bt1 = 0.3 (MR)",
  data_category="GWAS/ExWAS sumstats", file_formats="tsv.gz (GWAS-SSF); tsv (manifest, truth)", genome_build="GRCh38", ancestries="AFR;EAS;EUR",
  current_status="exists in repo", current_location="release core-sim-sumstats-panel-v1", strategy="synthetic", source_url="(generated from release core-1kg-hg38-panel-geno-v1 LD; rsIDs from HapMap 3.3 hg38 Broad bundle)", license="ours", redistributable="yes",
  full_size_approx="n/a", test_size_approx="21 MB (12 sumstats files 1.2-2.2 MB + truth/manifest)", storage="shared test-data repo release asset", ci_tier="core",
  build_recipe="datasets/core-sim-sumstats-panel/build.sh: option B. Per ancestry/LD block z = sqrt(N)*(R o T)s + e, e~MVN(0,R) with R from the ancestry's 100 fixture samples (MAF>=0.01), T = 250 kb Gaussian distance taper on the signal term; 1,000 polygenic causal variants (trait rg qt1-qt2 0.5, cross-ancestry 0.8) + 7 planted variants; bt1 = 0.3*qt1 + own. Seeded (nftk-sumstats-v1)",
  feasibility="high", blocker="n", notes="Decision D8; renamed from CORE_SIM_SUMSTATS_PANEL. Built 2026-12-02. LDSC/Popcorn on 5 chromosomes with 100-sample LD are noisy: assert ranges/signs against truth_traits.tsv/truth_rg.tsv. variant_id joins to the core fixture .bim/.pvar and superpop LD ref. No real GWAS Catalog/Open Targets study included (known truth preferred; see DECISIONS D8)", verified="n/a")

d(dataset_id="SYN_GWAS_SUMSTATS_HM3", name="Simulated sumstats on the region panel's HapMap3 SNPs (legacy GWAMA/PRScsx layout)",
  description="{AFR,EAS,EUR,POP1,POP2,POP3}.{bin,quant}_PHENO{1,2}.sumstats.sim.txt.gz; columns RSID, ID_CHR:POS, ID_CHR:POS:REF:ALT, #CHROM (chr-prefixed), BP, A1 (=ALT), A2, BETA, [OR], SE, P, A1_FREQ, N, [N_CASES, N_CONTROLS]. HapMap3 SNPs of R1-R7 + chr22 backbone (40-50k per ancestry). Same simulation/truth as CORE_SIM_SUMSTATS_PANEL: AFR/EAS/EUR = the core files restricted to HapMap3 SNPs; POP1/2/3 = independent cohorts with EUR/AFR/EAS LD",
  data_category="GWAS/ExWAS sumstats", file_formats="txt.gz (tab-separated); tsv (manifest, truth)", genome_build="GRCh38", ancestries="AFR;EAS;EUR",
  current_status="exists in repo", current_location="release syn-gwas-sumstats-hm3-v1",
  strategy="synthetic", source_url="(generated; core-1kg-hg38-panel-geno-v1 LD + HapMap 3.3 hg38 Broad bundle SNP set)", license="ours", redistributable="yes",
  full_size_approx="n/a", test_size_approx="28 MB (24 files 0.97-1.44 MB + truth/manifest)", storage="shared test-data repo release asset", ci_tier="core",
  build_recipe="datasets/syn-gwas-sumstats-hm3/build.sh (engine datasets/core-sim-sumstats-panel/scripts/simulate_sumstats.py --mode hm3). Replaces Test_Data/simulate_gwas_sumstats.py (random stats, chr21/22, cluster HapMap path)",
  feasibility="high", blocker="n", notes="Decision D8. Built 2026-12-02. Chromosomes are now 1,2,10,19,22 (not 21/22): PRScsx configs need chromosome_list [1,2,10,19,22] and matching LD panels. #CHROM is chr-prefixed; PRScsx and GWAMA_META both strip it.", verified="n/a")

d(dataset_id="SYN_GWAS_SUMSTATS_SAIGE_MARKERS", name="Simulated sumstats on SAIGE extdata markers (existing)",
  description="POP1-3 bin/quant sumstats on the 100 SAIGE markers (fake positions)",
  data_category="GWAS/ExWAS sumstats", file_formats="txt.gz", genome_build="none (fake positions)", ancestries="n/a",
  current_status="generated by script", current_location="Plink_Clump/test_data; Test_Data/simulate_gwas_sumstats_saige_extdata.py",
  strategy="synthetic", source_url="(generated)", license="ours", redistributable="yes", full_size_approx="n/a", test_size_approx="<1 MB",
  storage="in pipeline repo", ci_tier="core", build_recipe="Existing script (reads SAIGE bim from an LPC copy; point it at the in-repo copy)",
  feasibility="high", blocker="n", notes="Fake coordinates break annotation and catalog lookups; use CORE fixtures for those tests", verified="n/a")

d(dataset_id="SYN_EXWAS_SUMSTATS", name="Simulated ExWAS singles/regions sumstats",
  description="3 cohorts x 2 phenotypes (binary + quantitative), SAIGE-style regions and singles sumstats on the 147 Ensembl 113 genes and variants of SYN_SAIGE_GROUP_FILES, with planted signal",
  data_category="GWAS/ExWAS sumstats", file_formats="txt.gz", genome_build="GRCh38", ancestries="POP1-3 labels",
  current_status="exists in repo", current_location="pmbb-nf-toolkit-exwas-meta-analysis tests/data (make_fixture.py, ~590 KB)",
  strategy="synthetic", source_url="(generated; SYN_SAIGE_GROUP_FILES + Ensembl 113 gene coordinates)", license="ours", redistributable="yes",
  full_size_approx="n/a", test_size_approx="~590 KB", storage="in pipeline repo", ci_tier="core",
  build_recipe="tests/data/make_fixture.py in the pipeline repo (seeded; binary effects in trait SD units)", feasibility="high", blocker="n", notes="Replaces the legacy HapMap3 + Ensembl 111 fixture (2026-12-09)", verified="y")

d(dataset_id="SYN_GWAMA_META_OUTPUT", name="GWAMA meta output for sumstats_munging",
  description="GWAMA-format meta sumstats (variant_id, CHR, POS, reference_allele, other_allele, eaf, OR, OR_se, OR_95L/U, z, p-value, n_studies)",
  data_category="GWAS/ExWAS sumstats", file_formats="tsv.gz", genome_build="GRCh38", ancestries="AFR;EUR;ALL",
  current_status="exists only on LPC", current_location="LPC only (PMBB-derived, do not use)",
  strategy="synthetic", source_url="(generated)", license="ours", redistributable="yes", full_size_approx="n/a", test_size_approx="<2 MB",
  storage="in pipeline repo", ci_tier="core",
  build_recipe="Run GWAMA_META on CORE_SIM_SUMSTATS_PANEL per-cohort splits (chains the pipelines), or write rows directly",
  feasibility="high", blocker="n", notes="Shows pipeline chaining: GWAMA output -> munging -> locus/LDSC", verified="n/a")

d(dataset_id="SYN_SAIGE_EXTDATA_GENO", name="SAIGE extdata genotypes (existing)",
  description="SAIGE package example genotypes: genotype_100markers_2chr (bed/pgen/bgen/vcf, split by chr), nfam_100_..._poly bed (step1), _22chr subsets, alt-major flip fixture, chunked bed + chunks_manifest. 1,000-10,000 samples, fake positions",
  data_category="genotypes", file_formats="bed/bim/fam; pgen/pvar/psam; bgen+bgi+sample; vcf.gz+csi; txt/tsv", genome_build="none (fake positions 1..N)", ancestries="n/a",
  current_status="exists in repo", current_location="release syn-saige-extdata-geno-v1",
  strategy="public full", source_url="https://github.com/saigegit/SAIGE/tree/99f9346fb7c79841db490c81b5bcb7bf751b9df7/extdata/input; derived copies from pmbb-nf-toolkit-saige-family test_data @ b4d489187efe2f7235e80e19e0a4d5b2483ae7e4", license="GPL-3.0", redistributable="yes",
  full_size_approx="extdata 158 MB", test_size_approx="41 MB (53 files + SHA256SUMS), deduplicated", storage="shared test-data repo release asset", ci_tier="core",
  build_recipe="datasets/syn-saige-extdata-geno/build.sh: pinned copies (SAIGE 99f9346 + public saige-family b4d4891), one per distinct file by git blob hash, sha256-checked via manifest.tsv; allele-flip fixture rebuilt with scripts/make_alt_major_fixture.py",
  feasibility="high", blocker="n", notes="Decision D21. Fake coordinates: use CORE_1KG for coordinate-aware tests. _22chr step-1 prefix: only the .bim is published; link nfam_..._poly.bed/.fam to _22chr.bed/.fam (upstream files are identical). Not published: truncated SVP _22chr.bed, SGATE genotype_100markers.bim (really a .bed), unused genotype_100markers.* and the uncompressed vcf. GWAS plink2 test should use the published chr1/chr2 pgen/psam (its own copy differs only in a pgen header flag and psam FID column).", verified="y")

d(dataset_id="SYN_SAIGE_EXTDATA_PHENO", name="SAIGE extdata phenotypes (+survival, exposures, edge cases) (existing)",
  description="pheno_1000samples* (IID, y_quantitative, y_binary, x1, x2, a1..a10), survival variant, with_exposures, POP2 all-missing edge case",
  data_category="phenotypes/covariates", file_formats="txt; csv", genome_build="n/a", ancestries="n/a",
  current_status="exists in repo", current_location="release syn-saige-extdata-pheno-v1",
  strategy="public full", source_url="https://github.com/saigegit/SAIGE/tree/99f9346fb7c79841db490c81b5bcb7bf751b9df7/extdata/input; test variants from pmbb-nf-toolkit-saige-family @ b4d4891 and pmbb-nf-toolkit-plink-2.0-gwas @ 3fb77ea", license="GPL-3.0 (SAIGE extdata; test edits ours)", redistributable="yes",
  full_size_approx="<1 MB", test_size_approx="0.6 MB (13 files + SHA256SUMS)", storage="shared test-data repo release asset", ci_tier="core", build_recipe="datasets/syn-saige-extdata-pheno/build.sh: pinned copies, one per distinct file, sha256-checked via manifest.tsv. Cohort tables live in SYN_COHORT_TABLES (not repeated). Includes the toy pheno_descriptions_categories.csv stand-in for REF_PHECODE_DEFINITIONS",
  feasibility="high", blocker="n", notes="Decision D21. Plink_2.0_GWAS's blank-free data_csv is published as pheno_1000samples.txt_withdosages_withBothTraitTypes.complete.csv; the SVP x1/x2 description table as pheno_descriptions_categories.x1_x2.csv", verified="y")

d(dataset_id="SYN_SAIGE_SPARSE_GRM", name="SAIGE extdata sparse GRM (existing)",
  description="sparseGRM_relatednessCutoff_0.125_2000_randomMarkersUsed.sparseGRM.mtx + sampleIDs",
  data_category="genotypes", file_formats="mtx; txt", genome_build="n/a", ancestries="n/a",
  current_status="exists in repo", current_location="pmbb-nf-toolkit-saige-family test_data", strategy="public full",
  source_url="https://github.com/saigegit/SAIGE/tree/main/extdata", license="GPL-3.0", redistributable="yes",
  full_size_approx="<5 MB", test_size_approx="<5 MB", storage="in pipeline repo", ci_tier="core", build_recipe="Keep",
  feasibility="high", blocker="n", notes="", verified="y")

d(dataset_id="SYN_COHORT_TABLES", name="Cohort membership / related / sample lists (existing)",
  description="Cohort 0/1 tables, related-sample lists and random-sample lists. kg_panel.*: for the 500 core-fixture samples: cohorts.csv (IID + ALL, ALL_F, ALL_M, {AFR,AMR,EAS,EUR,SAS}_{ALL,F,M}), related_samplelist.txt (10 IDs, synthetic: not real relatives), random_sample_list.txt (#FID IID, 400). saige_extdata.*: the existing tables for the SAIGE example samples (1a1..): cohorts.csv (IID,POP1-3), cohorts.IND_ID.csv, related_samplelist.txt (13), random_sample_list.txt (777), one deduplicated copy each",
  data_category="sample/ancestry metadata", file_formats="csv; txt", genome_build="n/a", ancestries="AFR;AMR;EAS;EUR;SAS",
  current_status="exists in repo", current_location="release syn-cohort-tables-v1",
  strategy="synthetic", source_url="(generated); saige_extdata.* from public github.com/PMBB-Informatics-and-Genomics pmbb-nf-toolkit-plink-2.0-gwas@3fb77ea, pmbb-nf-toolkit-saige-family@b4d4891, pmbb-nf-toolkit-plink2-score@656ffb1", license="ours", redistributable="yes", full_size_approx="<100 KB", test_size_approx="68 KB (7 files)",
  storage="shared test-data repo release asset", ci_tier="core", build_recipe="datasets/syn-cohort-tables/build.sh: kg_panel.* from datasets/_common/samples.tsv via make_kg_cohorts.py (seeded sha256 ranking, nftk-cohort-v1); saige_extdata.* fetched byte-for-byte from the public pipeline repos at pinned commits and checked against pinned sha256 values; byte-identical rebuild (--verify)",
  feasibility="high", blocker="n", notes="Decision D7 (cohort tables). Pairs with CORE_SIM_PHENO_COVAR (kg_panel.*) and SYN_SAIGE_EXTDATA_* (saige_extdata.*). The kg_panel related list only exercises related_list: the 1000G set is unrelated by design. Pipeline repos can delete their 42+6+5+4 copies once CI fetches this release. Production defaults are PMBB sample tables on the LPC", verified="n/a")

d(dataset_id="SYN_SAIGE_GROUP_FILES", name="SAIGE group files for the core genotypes",
  description="SAIGE group files syn_saige_group.chr{1,2,10,19,22}.txt over 147 R1-R7 protein-coding genes (Ensembl 113 ENSG region names), variant IDs chrN:pos:ref:alt matching core-1kg-hg38-panel-geno-v1, anno pLoF/missense/synonymous from bcftools csq on Ensembl_canonical transcripts; plus genes.tsv, variants.tsv, gene_list.txt",
  data_category="variant annotation DB/cache", file_formats="txt; tsv", genome_build="GRCh38 (chr-prefixed, Ensembl 113)", ancestries="n/a",
  current_status="exists in repo", current_location="release syn-saige-group-files-v1 (old toy GENE1 files remain in pmbb-nf-toolkit-saige-family test_data until the pipeline switches)",
  strategy="synthetic", source_url="Ensembl 113 GFF3 + DNA FASTA chr1/2/10/19/22 (sha256-pinned) + core pvar", license="ours (derived from Ensembl, no restrictions)", redistributable="yes",
  full_size_approx="<100 KB", test_size_approx="165 KB", storage="shared test-data repo release asset", ci_tier="core",
  build_recipe="datasets/syn-saige-group-files/build.sh: bcftools csq -l on Ensembl 113 GFF3, canonical transcripts, most severe class per gene; byte-identical rebuild (--verify)",
  feasibility="high", blocker="n", notes="Decision D15. CI grouptest_annotation must be 'pLoF,missense,synonymous,pLoF;missense' (no damaging/other missense split). Smoke-tested with SAIGE 1.3.6 step1+step2 set tests; SAIGE step1 needs a numeric-chromosome .bim. All 147 region names are in ref-ensembl-gene-coords-v1. Production uses PMBB VEP/BRAVA group files on the LPC. Verified: rebuild byte-identical 2026-12-02", verified="y")

d(dataset_id="SYN_VEP_GROUP_FILES_CHR22", name="Realistic group files from the VEP fixture",
  description="SAIGE group files with real pLoF/damaging_missense/other_missense/synonymous masks for chr22 genes, produced by VEP make_group_files on SYN_VEP_INPUT_VCF",
  data_category="variant annotation DB/cache", file_formats="txt", genome_build="GRCh38", ancestries="n/a",
  current_status="missing", current_location="", strategy="toy-built-from-public", source_url="(VEP pipeline output)", license="ours (derived from stand-in scores)", redistributable="yes",
  full_size_approx="n/a", test_size_approx="<1 MB", storage="in pipeline repo", ci_tier="extended",
  build_recipe="Run VEP with make_group_files=true on the chr22 fixture, using SYN_VEP_PLUGIN_OUTPUTS stand-ins for CADD/dbNSFP/SpliceAI; then SAIGE ExWAS on CORE_1KG with matching variant IDs",
  feasibility="med", blocker="n", notes="Chains VEP -> SAIGE ExWAS/SGBP -> ExWAS meta", verified="n/a")

d(dataset_id="SYN_GENE_LOC_TOY", name="Toy gene location / gene list files (existing)",
  description="test_data_gene_loc*.txt (GENE1 chr1 1-90 ...), gene_list.txt; ExWAS meta 100-gene Ensembl subset",
  data_category="gene/transcript annotation", file_formats="txt", genome_build="none / GRCh38 (ExWAS subset)", ancestries="n/a",
  current_status="exists in repo", current_location="pmbb-nf-toolkit-saige-family test_data; ExWAS_Meta_Analysis/test_data", strategy="synthetic", source_url="(generated)", license="ours", redistributable="yes",
  full_size_approx="<50 KB", test_size_approx="<50 KB", storage="in pipeline repo", ci_tier="core", build_recipe="Keep", feasibility="high", blocker="n", notes="", verified="n/a")

d(dataset_id="SYN_PGS_WEIGHTS", name="PGS weight files (existing toy + proposed chr22)",
  description="Score files CHR, ID, POS, A1, A2, PGS. tests/data/saige_extdata/: the legacy toy weights on SAIGE markers. tests/data/kg_panel/: seeded synthetic EUR/AFR LDL weights on CORE_1KG_HG38_PANEL_GENO variants (make_weights.py, 2026-12-09). Proposed: PRScsx output on CORE fixtures",
  data_category="PGS weights", file_formats="txt", genome_build="none / GRCh38", ancestries="n/a",
  current_status="exists in repo", current_location="pmbb-nf-toolkit-plink2-score tests/data/{saige_extdata,kg_panel} (~40 KB)", strategy="synthetic", source_url="(generated)", license="ours", redistributable="yes",
  full_size_approx="<100 KB", test_size_approx="<100 KB", storage="in pipeline repo", ci_tier="core", build_recipe="Keep; add chained PRScsx -> Plink2_Score weights on chr22",
  feasibility="high", blocker="n", notes="", verified="n/a")

d(dataset_id="SYN_PHEWAS_META_FIXTURE", name="SAIGE PheWAS-meta synthetic fixture (existing)",
  description="Synthetic biobank YAMLs, exposure_encoding.tsv, *.variant_phewas.saige.gz, expected_meta.tsv",
  data_category="GWAS/ExWAS sumstats", file_formats="yaml; tsv; gz", genome_build="n/a", ancestries="n/a",
  current_status="exists in repo", current_location="pmbb-nf-toolkit-saige-family test_data/PheWAS_META (make_fixture.py, seed 20261110)", strategy="synthetic",
  source_url="(generated)", license="ours", redistributable="yes", full_size_approx="276 KB", test_size_approx="276 KB", storage="in pipeline repo", ci_tier="core",
  build_recipe="Keep; add to the weekly CI matrix (missing today)", feasibility="high", blocker="n", notes="", verified="n/a")

d(dataset_id="SYN_EHR_PHENOTYPING", name="Synthetic EHR tables for phenotyping (existing)",
  description="P001-P020 covariates, ICD9+ICD10 conditions, lipid labs, BMI vitals, sample list, test YAML configs, frozen expected filter outputs, long-format input",
  data_category="EHR/OMOP tables", file_formats="tsv; yaml", genome_build="n/a", ancestries="n/a",
  current_status="exists in repo", current_location="pmbb-nf-toolkit-phenotyping test_data/PMBB (synthetic despite the name), test_data/input_long_format.tsv",
  strategy="synthetic", source_url="(generated)", license="ours", redistributable="yes", full_size_approx="~70 KB", test_size_approx="~70 KB",
  storage="in pipeline repo", ci_tier="core",
  build_recipe="Keep. Rename folder to synthetic/. Add an extended set (e.g. 1-5k people) made with Synthea (OMOP export) for scale and OMOP-shaped inputs; delete the empty get_pmbb_test_data.sh",
  feasibility="high", blocker="n", notes="CI runs pytest only; add a nextflow -profile test job", verified="n/a")

d(dataset_id="SYN_PREDIXCAN_FIXTURE", name="PrediXcan synthetic VCF chunks + model DBs (existing)",
  description="4 DS-format VCF chunks (8 samples, chr21/22), en_Tissue_A/B.db (weights+extra), tissue/chunk lists, expected_split_genes.csv. Covers split genes, missing SNPs and allele flips",
  data_category="QTL/model weights", file_formats="vcf.gz; sqlite .db; txt; csv", genome_build="GRCh38 (synthetic positions)", ancestries="n/a",
  current_status="exists in repo", current_location="pmbb-nf-toolkit-predixcan test_data (make_test_data.py, seed 20261110)", strategy="synthetic", source_url="(generated)", license="ours", redistributable="yes",
  full_size_approx="~72 KB", test_size_approx="~72 KB", storage="in pipeline repo", ci_tier="core",
  build_recipe="Keep. CI needs MetaXcan cloned at the pinned commit. Also reuse the DB generator for S-PrediXcan tests in post-GWAS",
  feasibility="high", blocker="n", notes="tests/test_pxcommon.py parses the real run config (PMBB path strings); make it skip when the file is absent", verified="n/a")

d(dataset_id="SYN_VEP_INPUT_VCF", name="Public sites-only VCFs for VEP (replacement)",
  description="Sites-only VCFs chromosome_{1,2,10,19,22}.info.vcf.gz (no INFO, IDs chr<N>_<POS>_<REF>_<ALT>) with 4,527 records in R1-R7: seeded per-region sample of 1000G 30x sites enriched for coding (exon +-50 bp) plus ClinVar 20261122 P/LP records; covers exonic/non-exonic SNVs and indels, multiallelics, missense, stop_gained, frameshift, splice. Plus chromosome_list.txt (chunks_file), batches.tsv (batches_file), variants.tsv (class per record), summary.tsv",
  data_category="genotypes", file_formats="vcf.gz + tbi; txt; tsv", genome_build="GRCh38 (chr-prefixed)", ancestries="n/a",
  current_status="exists in repo", current_location="release syn-vep-input-v1 (legacy PMBB-site test VCFs remain in the VEP pipeline until it switches)",
  strategy="public subset", source_url="1000G 30x NYGC phased panel (shared 500-sample subset, datasets/_common/fetch_1kg_panel.sh) + https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/archive_2.0/2026/clinvar_20261122.vcf.gz + Ensembl 113 GTF (exons)", license="open (IGSR); ClinVar public domain; Ensembl no restrictions", redistributable="yes",
  full_size_approx="n/a", test_size_approx="369 KB (5 VCFs 39 KB + tbi, variants.tsv 311 KB)", storage="shared test-data repo release asset", ci_tier="core",
  build_recipe="datasets/syn-vep-input/build.sh: 1000G records in R1-R7 (--regions-overlap pos, no symbolic ALTs, AC>0); classes clinvar/multi/exonic/non-exonic x snv/indel; seeded sample per region (300 exonic SNV, 80 exonic indel, 100 non-exonic SNV, 30 non-exonic indel, 40 multiallelic positions) + up to 40 ClinVar-only P/LP per region; byte-identical rebuild (--verify); --check runs VEP 113 with ref-vep-cache-v1 + ref-grch38-fasta-v1",
  feasibility="high", blocker="n", notes="Decision D31. Shared release asset (not in the VEP repo): the VEP repo doesn't exist yet, and SYN_VEP_PLUGIN_OUTPUTS and VEP-made SAIGE group files chain on it. VEP 113 check: all 4,527 annotated, 434 missense, 60 stop_gained, 102 frameshift, 51 splice acceptor/donor. Verified: rebuild byte-identical 2026-12-09", verified="y")

d(dataset_id="SYN_VEP_PLUGIN_OUTPUTS", name="Synthetic VEP plugin data stand-ins (CADD, dbNSFP, SpliceAI)",
  description="Fabricated-score stand-ins with the real file names and layouts for the SYN_VEP_INPUT_VCF variants (all 3 ALTs per SNV position, every indel): CADD whole_genome_SNVs.tsv.gz + gnomad.genomes.r4.0.indel.tsv.gz, dbNSFP4.9a_grch38.gz (4.x column subset incl. REVEL_score and the columns the VEP config requests) + readme, SpliceAI spliceai_scores.raw.{snv,indel}.hg38.vcf.gz; bgzip + tabix; truth.tsv, NOTICE.txt. Mock VEP tab outputs for unit tests are not included",
  data_category="variant annotation DB/cache", file_formats="tsv.gz+tbi; vcf.gz+tbi; tsv; txt", genome_build="GRCh38 (bare chromosome names, as the real files)", ancestries="n/a",
  current_status="exists in repo", current_location="release syn-vep-plugin-outputs-v1",
  strategy="synthetic", source_url="(generated) from syn-vep-input-v1 + Ensembl 113 GFF3 (bcftools csq for amino-acid changes)", license="ours (fabricated scores; coordinates from 1000G/ClinVar, gene models Ensembl)", redistributable="yes", full_size_approx="n/a", test_size_approx="642 KB (CADD 10,559 rows, dbNSFP 1,613 rows, SpliceAI 9,539 records)",
  storage="shared test-data repo release asset", ci_tier="core",
  build_recipe="datasets/syn-vep-plugin-outputs/build.sh: bcftools csq -l on Ensembl 113 GFF3; seeded sha256-based scores per allele by consequence class (high CADD for LoF/ClinVar P/LP, 15% of missense REVEL >= 0.773, SpliceAI DS >= 0.5 at splice sites); byte-identical rebuild (--verify); --check runs VEP 113 with the CADD, dbNSFP and SpliceAI plugins",
  feasibility="high", blocker="n", notes="Decision D32. Gets around licences that forbid redistribution (dbNSFP, SpliceAI, CADD, REVEL) while still running the real VEP plugins. VEP 113 check: CADD on 4,521/4,527 records, REVEL on 435/435 missense with a row, SpliceAI on 3,971/3,981 (misses are 3'-shifted indels in repeats, same with real data); group-file thresholds have hits (CADD>=28.1 312, REVEL>=0.773 103, SpliceAI>=0.2 247). Verified: rebuild byte-identical 2026-12-09", verified="y")

d(dataset_id="SYN_POSTGWAS_GENE_LISTS", name="Toy gene lists / upstream outputs for post-GWAS downstream modules",
  description="genes.tsv files as written by MAGMA/TWAS/SMR, with planted pathway overlaps; MAGMA gene z-scores for scDRS",
  data_category="gene sets/pathways", file_formats="tsv, MAGMA .genes.out, scDRS .gs", genome_build="GRCh38 (Ensembl 113 gene coords, chr-prefixed; MAGMA .genes.out numeric CHR)", ancestries="n/a",
  current_status="exists in repo", current_location="release syn-postgwas-gene-lists-v1", strategy="synthetic", source_url="(generated)", license="ours", redistributable="yes",
  full_size_approx="n/a", test_size_approx="56 KB (8 files + SHA256SUMS)", storage="shared test-data repo release asset", ci_tier="core",
  build_recipe="datasets/syn-postgwas-gene-lists/build.sh: seeded script (random.Random('nftk-postgwas-v1')) over the ref-msigdb panel gene universe (154 genes); 14 signal genes (Reactome plasma-lipoprotein set panel members + regions.bed anchors) nominated by MAGMA (14), TWAS (9), SMR (8); scDRS gs + zscore; pathway_overlap.tsv and truth.tsv; depends on ref-msigdb-v1 (checksum-checked); byte-identical rebuild (--verify)",
  feasibility="high", blocker="n", notes="Decision D14. Later replace with real chained outputs. Verified: rebuild byte-identical 2026-12-02", verified="y")

# ======================= PUBLIC REFERENCES =======================
d(dataset_id="REF_GRCH38_FASTA", name="GRCh38 reference FASTA",
  description="Primary assembly FASTA (+fai). VEP expects the Broad Homo_sapiens_assembly38 with chr stripped (_nochr)",
  data_category="reference genome", file_formats="fasta.gz (bgzip) + fai/gzi; bed (unmasked intervals)", genome_build="GRCh38 (Ensembl 113, chr-prefixed)", ancestries="n/a",
  current_status="exists in repo", current_location="release ref-grch38-fasta-v1",
  strategy="public subset", source_url="https://ftp.ensembl.org/pub/release-113/fasta/homo_sapiens/dna/Homo_sapiens.GRCh38.dna.chromosome.{1,2,10,19,22}.fa.gz",
  license="GRCh38 sequence: GRC/INSDC, no restrictions; Ensembl data: no restrictions on use or redistribution", redistributable="yes", full_size_approx="3.25 GB (Broad, uncompressed); 882 MB gz (Ensembl)", test_size_approx="15.2 MB (ref_grch38_panel.fa.gz 15.0 MB + .fai/.gzi; chr1/2/10/19/22 full-length, N outside the panel, chr22 whole)",
  storage="shared test-data repo release asset", ci_tier="core",
  build_recipe="Ensembl 113 unmasked per-chromosome FASTA (sha256-pinned); rename to chrN; keep R1-R5 and all of chr22, mask everything else to N with bedtools maskfasta (full-length contigs, real coordinates); concat in karyotypic order; bgzip + samtools faidx (.fai/.gzi). datasets/ref-grch38-fasta/build.sh",
  feasibility="high", blocker="n", notes="Decision D9. chr-prefixed, no _nochr copy: VEP 113 FastaSequence.pm looks up names with and without the chr prefix, so it works with the Ensembl bare-name cache. The VEP pipeline's Homo_sapiens_assembly38_nochr.fasta param should point at ref_grch38_panel.fa.gz. REF-checked against every record of core-1kg-hg38-panel-geno-v1 (0 mismatches). Variants outside R1-R7/chr22 land in N.", verified="y")

d(dataset_id="REF_VEP_CACHE", name="Ensembl VEP offline cache (homo_sapiens, indexed, GRCh38)",
  description="Transcript/regulatory/variant cache for --everything (SIFT, PolyPhen, MANE, existing variants, gnomAD/1KG AF). Version must match the container (currently release 113)",
  data_category="variant annotation DB/cache", file_formats="VEP cache dir (homo_sapiens/113_GRCh38/<chr>/)", genome_build="GRCh38", ancestries="n/a",
  current_status="exists in repo", current_location="release ref-vep-cache-v1",
  strategy="public subset", source_url="https://ftp.ensembl.org/pub/release-113/variation/indexed_vep_cache/ (current is 116: homo_sapiens_vep_116_GRCh38.tar.gz)",
  license="Ensembl: no restrictions (disclaimer page, checked 2026-12-02); COSMIC and HGMD-PUBLIC records removed (no-redistribution licences); remaining third-party content public domain/CC0/open", redistributable="yes", full_size_approx="26 GB tar.gz (exceeds standard runner disk with extraction)", test_size_approx="96 MB (tar.gz 95.7 MB + manifest 4 KB; 32 files, region panel R1-R7 bins only)",
  storage="shared test-data repo release asset", ci_tier="core",
  build_recipe="datasets/ref-vep-cache/build.sh: fetch info.txt, chr_synonyms.txt and the 22 panel 1 Mb bins from the nf-core annotation-cache mirror (MD5-pinned in sources.tsv; --from-ensembl streams the Ensembl tarball instead), remote-tabix all_vars.gz to R1-R7, drop COSMIC/HGMD rows, deterministic tar.gz. build.sh --check runs VEP 113.4 --offline --everything on the core fixture. Re-cut on each VEP bump",
  feasibility="med", blocker="n", notes="Hardest data item, but feasible. nf-core vep_cache_113 is a 32 KB stub (good only for load tests); ensembl-vep t/testdata cache is release 84 (too old). Do it once on a large runner or locally and publish the slice. v1 built 2026-12-02: VEP 113.4 offline check passes (95,005 variants, transcripts, consequences, SIFT/PolyPhen, MANE, HGVS with REF_GRCH38_FASTA, gnomAD AF, CLIN_SIG populated; SOMATIC empty by design). Variants outside R1-R7 (including the chr22 backbone) annotate as intergenic.", verified="y")

d(dataset_id="REF_VEP_ALPHAMISSENSE", name="AlphaMissense hg38 scores",
  description="AlphaMissense_hg38.tsv.gz (+tbi) for the VEP AlphaMissense plugin",
  data_category="variant annotation DB/cache", file_formats="tsv.gz + tbi", genome_build="GRCh38", ancestries="n/a",
  current_status="exists only on LPC", current_location="LPC (path in the private site repo)",
  strategy="public subset", source_url="https://storage.googleapis.com/dm_alphamissense/AlphaMissense_hg38.tsv.gz (Zenodo 10813168)",
  license="CC BY 4.0 (since 2024-03; earlier CC BY-NC-SA)", redistributable="yes", full_size_approx="643 MB", test_size_approx="chr22 ~15 MB; window <1 MB",
  storage="in pipeline repo", ci_tier="core", build_recipe="tabix region of the fixture window; keep header; bgzip+tabix",
  feasibility="high", blocker="n", notes="", verified="y")

d(dataset_id="REF_VEP_CADD", name="CADD v1.7 GRCh38 (SNVs + gnomAD r4 indels; score-only files are enough for the plugin, inclAnno not needed)",
  description="whole_genome_SNVs.tsv.gz and gnomad.genomes.r4.0.indel.tsv.gz (score-only; production uses the inclAnno variants, which the plugin does not need) for the CADD plugin; CADD_PHRED/RAW feed group files",
  data_category="variant annotation DB/cache", file_formats="tsv.gz + tbi", genome_build="GRCh38", ancestries="n/a",
  current_status="exists only on LPC", current_location="LPC (path in the private site repo); DOWNLOAD.md in datasets/ref-vep-cadd (no release)",
  strategy="synthetic", source_url="https://cadd.gs.washington.edu/download (files pinned under https://krishna.gs.washington.edu/download/CADD/v1.7/GRCh38/)",
  license="free for non-commercial use; do not redistribute", redistributable="no", full_size_approx="SNVs 81 GB (no-anno) / larger inclAnno; indels 1.2 GB", test_size_approx="none published; user-built panel slice (build.sh --remote): SNVs 280 MB / 29,999,997 rows + indels 4.5 MB / 399,936 rows; CI uses synthetic stand-in (SYN_VEP_PLUGIN_OUTPUTS)",
  storage="instructions only", ci_tier="core",
  build_recipe="build.sh --remote (remote tabix of pinned v1.7 URLs, regions.bed R1-R7) or build.sh <SNV file> [<indel file>]; --verify checks committed CONTENT_SHA256. Core CI: synthetic stand-in in SYN_VEP_PLUGIN_OUTPUTS",
  feasibility="high", blocker="n", notes="Strategy is synthetic for the committed file; a fetch-on-the-fly real-data check is optional in the extended tier. Real data: DOWNLOAD.md in this repo (provider page or short steps), never a release asset; CI uses the synthetic stand-in in SYN_VEP_PLUGIN_OUTPUTS (in pipeline repo)", verified="y")

d(dataset_id="REF_VEP_CLINVAR", name="ClinVar GRCh38 VCF",
  description="clinvar.vcf.gz used as VEP --custom (CLNSIG, CLNREVSTAT, CLNDN)",
  data_category="variant annotation DB/cache", file_formats="vcf.gz + tbi", genome_build="GRCh38", ancestries="n/a",
  current_status="exists only on LPC", current_location="LPC (path in the private site repo)",
  strategy="public subset", source_url="https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz",
  license="public domain (NCBI)", redistributable="yes", full_size_approx="202 MB", test_size_approx="chr22 ~4 MB; window <200 KB",
  storage="in pipeline repo", ci_tier="core", build_recipe="bcftools view -r 22:<window>; pin the release date in the filename",
  feasibility="high", blocker="n", notes="Release date is not recorded today; record it", verified="y")

d(dataset_id="REF_VEP_DBNSFP", name="dbNSFP (4.9a academic) GRCh38",
  description="dbNSFP for the VEP dbNSFP plugin (LRT/SIFT/MutationTaster/PolyPhen2 preds, REVEL_score, transcript IDs)",
  data_category="variant annotation DB/cache", file_formats="tsv.gz + tbi", genome_build="GRCh38", ancestries="n/a",
  current_status="exists only on LPC", current_location="LPC (path in the private site repo); DOWNLOAD.md in datasets/ref-vep-dbnsfp (no release)",
  strategy="synthetic", source_url="https://www.dbnsfp.org/download (register with institutional email, access code, request links; current release 5.4a, same table format; provider also ships a VEP-ready tabix file per build)",
  license="academic CC BY-NC-ND 4.0 (no derivatives); commercial licence paid", redistributable="no", full_size_approx="~35-45 GB", test_size_approx="none published; CI synthetic stand-in <500 KB (SYN_VEP_PLUGIN_OUTPUTS); user panel slice not measured",
  storage="instructions only", ci_tier="core",
  build_recipe="build.sh dbNSFP<v>.zip (streams chr1/2/10/19/22 members with python -I zipfile) or build.sh <VEP-ready .gz>; output dbNSFP<v>_grch38.panel.gz + tbi (tabix -s1 -b2 -e2); keep dbNSFP<v> in the file name, the plugin parses the version from it. Core CI: synthetic stand-in with the dbNSFP 4.9a header and only the columns the plugin config requests (in SYN_VEP_PLUGIN_OUTPUTS)",
  feasibility="high", blocker="n", notes="No-derivatives licence rules out even a chr22 slice in a public repo. No reliable remote-tabix host. Real data: DOWNLOAD.md in this repo (provider page or short steps), never a release asset; CI uses the synthetic stand-in in SYN_VEP_PLUGIN_OUTPUTS (in pipeline repo)", verified="y")

d(dataset_id="REF_VEP_GNOMAD_EXOMES", name="gnomAD v4 exomes (gnomADc tabbed)",
  description="gnomad.ch.exomesv4.tabbed.tsv.gz for the gnomADc plugin (custom tabbed derivative of gnomAD v4 exomes)",
  data_category="variant annotation DB/cache", file_formats="tsv.gz + tbi", genome_build="GRCh38", ancestries="all gnomAD groups",
  current_status="exists only on LPC", current_location="LPC (path in the private site repo)",
  strategy="public subset", source_url="https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/vcf/exomes/gnomad.exomes.v4.1.sites.chr22.vcf.bgz",
  license="CC0", redistributable="yes", full_size_approx="exomes chr22 5.1 GB VCF", test_size_approx="window <1 MB",
  storage="in pipeline repo", ci_tier="core",
  build_recipe="bcftools view -r chr22:<window> on the remote bgz; reproduce the tabbed conversion (document the script that made gnomad.ch.*)",
  feasibility="high", blocker="n", notes="The script that produced the 'tabbed' file is not in the repo; find or rewrite it", verified="y")

d(dataset_id="REF_VEP_LOFTEE", name="LOFTEE GRCh38 data (human_ancestor, GERP bigWig, loftee.sql)",
  description="LoF plugin code (GRCh38 branch) plus human_ancestor.fa.gz(+fai,gzi), gerp_conservation_scores.homo_sapiens.GRCh38.bw, loftee.sql (PhyloCSF)",
  data_category="variant annotation DB/cache", file_formats="fa.gz; bigWig; sqlite", genome_build="GRCh38", ancestries="n/a",
  current_status="exists in repo", current_location="release ref-vep-loftee-v1",
  strategy="public subset", source_url="https://ftp.ensembl.org/pub/release-113/ (compara/conservation_scores/91_mammals.gerp_conservation_score/, fasta/ancestral_alleles/, gtf/homo_sapiens/); https://github.com/konradjk/loftee (grch38 branch, commit a46b502)",
  license="LOFTEE code Apache-2.0 (not MIT); GERP + ancestral sequence + GTF from Ensembl 113 (no restrictions); real loftee.sql (PhyloCSF) has no stated licence -> not redistributed, synthetic stand-in shipped, DOWNLOAD.md for the real file", redistributable="yes", full_size_approx="GERP bw 12.6 GB; human_ancestor 885 MB; loftee.sql.gz 30 MB", test_size_approx="75 MB total (GERP bw 62.4 MB, human_ancestor.fa.gz 12.1 MB + fai/gzi 0.4 MB, loftee.sql 1.35 MB synthetic, plugin tar.gz 1.6 MB)",
  storage="shared test-data repo release asset", ci_tier="extended",
  build_recipe="Ensembl 113 GERP bigWig read remotely per region (bigWigToBedGraph -chrom -start -end) -> bedGraphToBigWig; Ensembl 113 ancestral FASTA for chr1/2/10/19/22, N outside R1-R7, full-length contigs under both bare and chr names, bgzip+faidx; loftee.sql rebuilt in LOFTEE schema from Ensembl 113 GTF CDS exons with seeded-hash synthetic PhyloCSF scores; git archive of LOFTEE grch38 a46b502",
  feasibility="med", blocker="n", notes="Needed for make_group_files. Test whether LOFTEE tolerates a region-only ancestor FASTA (it may need full contigs: then pad with N). Full-length N-padded ancestor contigs used (LOFTEE runs samtools faidx; official VEP image lacks samtools, so the ancestral check is silently skipped unless the container has samtools). GERP bigWig uses bare contig names because LOFTEE queries by transcript seq_region_name (bare with the Ensembl cache). Checked with VEP 113.4 + ref-vep-cache panel cache: 62 LoF rows (HC 51, LC 11), GERP/PhyloCSF/ancestor all read (vep_check.md). PhyloCSF part is synthetic (D20).", verified="y")

d(dataset_id="REF_VEP_SPLICEAI", name="SpliceAI precomputed raw scores (snv, indel) hg38",
  description="spliceai_scores.raw.{snv,indel}.hg38.vcf.gz for the SpliceAI plugin; SpliceAI_pred feeds group files",
  data_category="variant annotation DB/cache", file_formats="vcf.gz + tbi", genome_build="GRCh38", ancestries="n/a",
  current_status="exists only on LPC", current_location="LPC (path in the private site repo); DOWNLOAD.md in datasets/ref-vep-spliceai (no release)",
  strategy="synthetic", source_url="https://basespace.illumina.com/s/otSPW8hnhaZR (Illumina account)",
  license="Illumina: free for academic/non-profit only; no redistribution", redistributable="no", full_size_approx="tens of GB", test_size_approx="none published; CI synthetic stand-in <200 KB (SYN_VEP_PLUGIN_OUTPUTS); user panel slice not measured",
  storage="instructions only", ci_tier="core",
  build_recipe="build.sh spliceai_scores.raw.snv.hg38.vcf.gz [spliceai_scores.raw.indel.hg38.vcf.gz]: bcftools view -R regions.bed --regions-overlap pos, bgzip + tabix -p vcf. Core CI: synthetic VCF with the SpliceAI INFO header (ALLELE|SYMBOL|DS_AG|DS_AL|DS_DG|DS_DL|DP_*) for fixture variants (in SYN_VEP_PLUGIN_OUTPUTS)",
  feasibility="high", blocker="n", notes="No anonymous download, so fetch-on-the-fly is not possible. Real data: DOWNLOAD.md in this repo (provider page or short steps), never a release asset; CI uses the synthetic stand-in in SYN_VEP_PLUGIN_OUTPUTS (in pipeline repo)", verified="y")

d(dataset_id="REF_1KG_HG38_PLINK", name="1000G Phase 3 hg38 per-superpopulation PLINK (production LD reference)",
  description="Full per-ancestry, per-chromosome biallelic deduplicated bfiles ({ANC}/{ANC}.chr{N}.snp.biallelic.dedup). This is the production version of CORE_1KG_HG38_PANEL_GENO",
  data_category="LD reference panel", file_formats="bed/bim/fam", genome_build="GRCh38", ancestries="ALL;AFR;AMR;EAS;EUR;SAS",
  current_status="exists in repo", current_location="release core-1kg-hg38-panel-geno-v1 (core_1kg_hg38_panel.superpop_ld_ref.tar.gz; production copy on LPC, path in the private site repo)",
  strategy="public subset", source_url="https://www.cog-genomics.org/plink/2.0/resources",
  license="IGSR open", redistributable="yes", full_size_approx="several GB", test_size_approx="5.5 MB tar.gz (CI subset, inside CORE_1KG_HG38_PANEL_GENO release)",
  storage="shared test-data repo release asset", ci_tier="core",
  build_recipe="CI: the per-superpop tarball of the CORE_1KG_HG38_PANEL_GENO release ({ANC}/{ANC}.chr{1,2,10,19,22}.snp.biallelic.dedup.{bed,bim,fam}; SNPs only, positions with one record, MAC>=1 per superpop). Document the LPC build recipe (lift/dedup) so it can be reproduced publicly",
  feasibility="high", blocker="n", notes="Two LPC copies with different suffixes (databases.md vs config); pick one. Source here is 20130502 lifted; the plink2 all_hg38 set is NYGC 30x", verified="y")

d(dataset_id="REF_HAPMAP3_B38", name="HapMap3 SNP set (b38 BED and LDSC w_hm3 snplist)",
  description="HapMap3 SNP positions on GRCh38 (BED) for LDSC LD-score restriction and simulators; w_hm3.snplist / hm3_no_MHC.list for rsID-based uses",
  data_category="variant annotation DB/cache", file_formats="bed; txt (plink range); snplist (SNP A1 A2); txt (chr:pos:ref:alt IDs)", genome_build="GRCh38 (chr-prefixed); rsIDs in snplist", ancestries="n/a",
  current_status="exists in repo", current_location="release ref-hapmap3-b38-v1",
  strategy="public subset", source_url="https://storage.googleapis.com/gcp-public-data--broad-references/hg38/v0/hapmap_3.3.hg38.vcf.gz (Broad GATK bundle, remote tabix)",
  license="HapMap: public, no restrictions (Broad GATK resource bundle, open bucket). Zenodo LDSC list (CC BY 4.0) not used", redistributable="yes", full_size_approx="~12-30 MB", test_size_approx="5.8 MB (57,340 SNPs: R1-R7 + all chr22; .bed, .range.txt, .snplist, .variant_ids.txt)",
  storage="shared test-data repo release asset", ci_tier="core",
  build_recipe="Broad HapMap 3.3 hg38 VCF, PASS biallelic SNPs (same filter as backbone, no MAF filter) inside R1-R7 or on chr22; first rsID of merged IDs; write BED (POS-1,POS,rsID,REF,ALT), PLINK range file (POS,POS,rsID), LDSC-style snplist (SNP A1=ALT A2=REF), chr:pos:ref:alt ID list. datasets/ref-hapmap3-b38/build.sh",
  feasibility="high", blocker="n", notes="Decision D10. chr22 rows == datasets/_common/backbone_chr22_hm3.bed. 53,173 SNPs match core-1kg-hg38-panel-geno IDs. the ldsc pipeline passes hapmap3_bed to plink2 --extract range (1-based): use ref_hapmap3_b38_panel.range.txt, or .bed with --extract bed0. Follow-up in pmbb-nf-toolkit-ldsc: fix the stale hapmap3_bed path in config.yaml/test_config.py. hm3_no_MHC = snplist (no chr6 in panel).", verified="y")

d(dataset_id="REF_ENSEMBL_GENE_COORDS", name="Ensembl GRCh38 gene coordinates (BioMart export / GTF)",
  description="gene_id, chromosome, start, end, gene_symbol table. SAIGE/ExWAS use release 111 (homo_sapiens_111_b38.txt); post-GWAS and the PMBB bundle use release 113 (ENSG_locations_symbols, with a renamed-header copy)",
  data_category="gene/transcript annotation", file_formats="tsv; gtf.gz (+tbi)", genome_build="GRCh38", ancestries="n/a",
  current_status="exists in repo", current_location="release ref-ensembl-gene-coords-v1",
  strategy="public subset", source_url="https://ftp.ensembl.org/pub/release-113/gtf/homo_sapiens/Homo_sapiens.GRCh38.113.gtf.gz",
  license="Ensembl: no restrictions", redistributable="yes", full_size_approx="GTF 64 MB (r113); table ~3 MB", test_size_approx="2.1 MB (2,062 genes; 2 x 106 KB tables + 1.9 MB GTF slice)",
  storage="shared test-data repo release asset", ci_tier="core",
  build_recipe="datasets/ref-ensembl-gene-coords/build.sh: Ensembl 113 GTF (sha256-pinned) -> all genes overlapping R1-R7 or the chr22 backbone span (2,062 genes, 579 protein-coding) -> genes.tsv (gene_id chromosome seq_region_start seq_region_end gene_symbol; SAIGE ExWAS/ExWAS_Meta) + genes.plink_clump.tsv (gene_id chrom start end gene_symbol; post-GWAS locus_definition) + chr-prefixed, position-sorted GTF slice with tabix index",
  feasibility="high", blocker="n", notes="Converged on release 113 (prod SAIGE/ExWAS used 111). chr-prefixed chromosome names. 859 unnamed genes use gene_id as gene_symbol. post-GWAS locus_definition annotate_nearest_gene compares chrom to an integer CHR, so it needs chr-prefix normalisation (TODO follow-up)", verified="y")

d(dataset_id="REF_NCBI_GENE_LOC", name="NCBI build-38 gene locations (MAGMA format)",
  description="NCBI38.gene.loc (Entrez ID, chr, start, end, strand, symbol). Also the /app/NCBI.gene.loc referenced by the SAIGE config",
  data_category="gene/transcript annotation", file_formats="txt", genome_build="GRCh38", ancestries="n/a",
  current_status="exists in repo", current_location="release ref-ncbi-gene-loc-v1",
  strategy="toy-built-from-public", source_url="https://ftp.ncbi.nlm.nih.gov/genomes/all/annotation_releases/9606/GCF_000001405.40-RS_2024_08/GCF_000001405.40_GRCh38.p14_feature_table.txt.gz",
  license="NCBI RefSeq: public domain / no NCBI restrictions (built ourselves; MAGMA's own aux file is not redistributed)", redistributable="yes",
  full_size_approx="~1 MB", test_size_approx="22 KB (564 protein-coding genes)", storage="shared test-data repo release asset", ci_tier="core",
  build_recipe="datasets/ref-ncbi-gene-loc/build.sh: NCBI RefSeq RS_2024_08 feature table (sha256-pinned) -> gene features, class protein_coding, Primary Assembly chromosomes -> genes overlapping R1-R7 or the chr22 backbone span -> MAGMA NCBI38.gene.loc layout (GeneID chr start end strand symbol, tab, no header)",
  feasibility="high", blocker="n", notes="Bare chromosome numbers (MAGMA 1.10 rejects chr22; tested: magma --annotate maps 67,884 of 135,665 core-fixture variants to 544 of 564 genes). Pipelines must strip chr from the core fixture .bim before MAGMA. SAIGE GWAS config /app/NCBI.gene.loc can point here or be deleted", verified="y")

d(dataset_id="REF_UCSC_CYTOBAND_HG38", name="UCSC hg38 cytoBand",
  description="cytoBand.txt with an added header (chrom, chromStart, chromEnd, name, gieStain)",
  data_category="gene/transcript annotation", file_formats="txt", genome_build="GRCh38", ancestries="n/a",
  current_status="exists only on LPC", current_location="LPC (path in the private site repo)",
  strategy="public full", source_url="https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/cytoBand.txt.gz",
  license="UCSC open", redistributable="yes", full_size_approx="12 KB gz", test_size_approx="12 KB", storage="in pipeline repo", ci_tier="core",
  build_recipe="Download, prepend header", feasibility="high", blocker="n", notes="", verified="y")

d(dataset_id="REF_ENSEMBL_REGULATORY_BUILD", name="Ensembl Regulatory Build GRCh38 (as 4-col BED)",
  description="Regulatory features converted to chrom/start/end/category BED for partitioned LDSC",
  data_category="variant annotation DB/cache", file_formats="gff3.gz -> bed", genome_build="GRCh38", ancestries="n/a",
  current_status="missing", current_location="placeholder ${project_root}/ldsc_family/annotations/ensembl_regulatory_build.PLACEHOLDER.bed",
  strategy="public subset", source_url="https://ftp.ensembl.org/pub/current/regulation/homo_sapiens/GRCh38/annotation/Homo_sapiens.GRCh38.regulatory_features.v116.gff3.gz",
  license="Ensembl: no restrictions", redistributable="yes", full_size_approx="6 MB gz", test_size_approx="chr22 <200 KB", storage="in pipeline repo", ci_tier="core",
  build_recipe="GFF3 -> BED (feature_type as category); filter chr22", feasibility="high", blocker="n", notes="No BED is shipped upstream", verified="y")

d(dataset_id="REF_GENETIC_MAP_B38", name="GRCh38 genetic map",
  description="cM positions for ldsc --ld-wind-cm, and for msprime simulation",
  data_category="LD reference panel", file_formats="plink .map", genome_build="GRCh38", ancestries="n/a",
  current_status="missing", current_location="", strategy="public subset",
  source_url="nf-core/test-datasets modules: genome/genetic_map/genome.GRCh38.chr22.plink.map",
  license="MIT (nf-core) / public HapMap", redistributable="yes", full_size_approx="~1.2 MB per chr", test_size_approx="1.2 MB",
  storage="in pipeline repo", ci_tier="extended", build_recipe="Fetch the nf-core file; plink --cm-map to fill bim CM", feasibility="high", blocker="n", notes="Optional future", verified="y")

d(dataset_id="REF_PRSCSX_LD_PANELS", name="PRS-CSx LD reference panels (1KG / UKBB, 5 ancestries)",
  description="ldblk_{1kg,ukbb}_{afr,amr,eas,eur,sas}/ldblk_*_chr{N}.hdf5 + snpinfo_*_hm3, plus top-level snpinfo_mult_{1kg,ukbb}_hm3",
  data_category="LD reference panel", file_formats="hdf5; txt", genome_build="GRCh37 positions (HapMap3)", ancestries="AFR;AMR;EAS;EUR;SAS",
  current_status="exists in repo", current_location="PRScsx/test_data/Input/LD_Panels_2CHR (real 1KG chr21-22, ~669 MB, not LFS; to be removed); real data: datasets/ref-prscsx-ld-panels/DOWNLOAD.md",
  strategy="toy-built-from-public", source_url="https://github.com/getian107/PRScsx (Dropbox links); mirror https://personal.broadinstitute.org/hhuang/public/PRS-CSx/Reference",
  license="MIT covers code only; no licence stated for the LD panels; UKBB panels derived from UK Biobank (approved-access data)", redistributable="no",
  full_size_approx="1KG: 3.8-5.6 GB per ancestry; UKBB 4.1-7.4 GB; snpinfo_mult ~106 MB", test_size_approx="0 (instructions only; CI stand-in CORE_1KG_HG38_PANEL_PRSCSX_LD is 81 MB)",
  storage="instructions only", ci_tier="core",
  build_recipe="Not redistributed. Users download from the PRS-CSx README links (DOWNLOAD.md). CI: CORE_1KG_HG38_PANEL_PRSCSX_LD, same layout, built from 1000G 30x",
  feasibility="high", blocker="n", notes="Licence checked 2026-12-02: repo MIT licence covers the Software only; panels on Dropbox / Broad personal pages have no stated licence; UKBB panels are derived from UK Biobank. Instructions only (DECISIONS D11). The 669 MB in the PRScsx pipeline repo should be replaced by the stand-in release and removed from that repo's history (follow-up in that repo)", verified="y")

d(dataset_id="CORE_1KG_HG38_PANEL_PRSCSX_LD", name="PRS-CSx-format LD reference built from the 1000G 30x panel (CI stand-in)",
  description="snpinfo_mult_1kg_hm3 + ldblk_1kg_{afr,amr,eas,eur,sas}.tar.gz (-> ldblk_1kg_<pop>/ldblk_1kg_chr{1,2,10,19,22}.hdf5 + snpinfo_1kg_hm3), exact upstream PRS-CSx '1kg' layout; 53,164 HapMap 3.3 rsID SNPs in R1-R7 + chr22 backbone; LD (r) from the repo's 100 samples per superpopulation; 700 blocks of 50-100 SNPs cut at the largest cM gap",
  data_category="LD reference panel", file_formats="hdf5; txt; tar.gz", genome_build="GRCh38 (BP); CHR as bare integers (PRS-CSx requires int)", ancestries="AFR;AMR;EAS;EUR;SAS",
  current_status="exists in repo", current_location="release core-1kg-hg38-panel-prscsx-ld-v1",
  strategy="toy-built-from-public", source_url="built from CORE_1KG_HG38_PANEL_GENO (1000G 30x NYGC) + HapMap 3.3 hg38 sites (https://storage.googleapis.com/gcp-public-data--broad-references/hg38/v0/hapmap_3.3.hg38.vcf.gz); format from https://github.com/getian107/PRScsx @bdf5f30",
  license="1000 Genomes / HapMap open data; LD computed by us", redistributable="yes",
  full_size_approx="81 MB (all 5 populations)", test_size_approx="81 MB total: afr 21.7 MB, amr 17.4 MB, eas 10.5 MB, eur 13.2 MB, sas 14.0 MB, snpinfo_mult 4.4 MB; CI downloads only the populations it uses (EUR+AFR ~39 MB)",
  storage="shared test-data repo release asset", ci_tier="core",
  build_recipe="datasets/core-1kg-hg38-panel-prscsx-ld/build.sh: HapMap3.3 rsID SNPs matched to core fixture variants; per-pop MAC>=2; exact r per block; h5py (track_times=False); deterministic tar+bgzip per population",
  feasibility="high", blocker="n", notes="Decision D11. CI stand-in for REF_PRSCSX_LD_PANELS (instructions only). BP is GRCh38, unlike upstream (GRCh37). 22,232 of 53,164 rsIDs are in the PRScsx container b37->b38 map (upstream HM3 set). Tested with PRScsx bdf5f30: --pop=EUR,AFR --meta=True runs; chr1/chr19 take seconds, chr22 (43,767 SNPs) ~3 min per 200 iterations, so fast CI should use --chrom=1,19", verified="n/a")

d(dataset_id="REF_PRSCSX_SNPINFO_B37_B38_MAP", name="PRScsx snpinfo b37->b38 position maps (in container)",
  description="snpinfo_mult_{1kg,ukbb}_hm3_map_b37_b38 (SNPINFO_ID, b37_CHR_BP, b38_CHR_BP), ~1.3M rows each; copied into /app by the Dockerfile",
  data_category="variant annotation DB/cache", file_formats="txt", genome_build="GRCh37->GRCh38", ancestries="n/a",
  current_status="exists in repo", current_location="PRScsx/docker/ (baked into container /app/)",
  strategy="toy-built-from-public", source_url="(made in-house from PRScsx snpinfo + liftover)", license="ours (derived from PRScsx snpinfo)", redistributable="unclear",
  full_size_approx="~50 MB each", test_size_approx="0 (lives in container)", storage="in pipeline repo", ci_tier="core",
  build_recipe="Keep in container; commit the script that generated it", feasibility="high", blocker="n", notes="PRScsx itself is cloned from master unpinned: pin it", verified="n/a")

d(dataset_id="REF_LOKI_DB", name="Biofilter LOKI knowledge database",
  description="loki.db SQLite (genes, rsIDs, positions; build 38) used by BIOFILTER_POSITIONS when annotate=true (nearest gene / rsID)",
  data_category="tool resource bundle", file_formats="sqlite", genome_build="GRCh38 (ucschg 38)", ancestries="n/a",
  current_status="exists in repo", current_location="release ref-loki-db-v1",
  strategy="toy-built-from-public", source_url="https://github.com/RitchieLab/biofilter (2.4.3 loki-build.py) + NCBI Gene (https://ftp.ncbi.nih.gov/gene/DATA/, snapshot 2026-12-01) + dbSNP b151 chr_rpts/RsMergeArch (https://ftp.ncbi.nih.gov/snp/organisms/human_9606/)",
  license="Biofilter code MIT (not redistributed); data NCBI public domain; UniProtKB cross-refs CC BY 4.0 (attributed)", redistributable="yes",
  full_size_approx="tens of GB (full, mostly dbSNP); Biofilter 4 bundle 21 GB, ~2 days to build", test_size_approx="29 MB (loki_panel.db 22 MB + loki_panel_sources.tar.gz 7.5 MB + manifest)",
  storage="shared test-data repo release asset", ci_tier="extended",
  build_recipe="loki-build.py 2.4.3 (unmodified, --cache-only --from-archive) --update entrez dbsnp --option dbsnp merges=yes,roles=no --finalize, on NCBI Gene rows for genes overlapping R1-R7 or the chr22 backbone span and dbSNP b151 rows at panel VCF positions; timestamps fixed, VACUUM, PYTHONHASHSEED=0; byte-identical rebuild (build.sh --verify; --sources for exact rebuild from the published filtered inputs)",
  feasibility="med", blocker="n", notes="Never tested anywhere today (annotate=false). Used by GWAS, SAIGE GWAS/GATE, GWAMA and Clump. The 2.4.3 container vs 4.x schema change matters. Alternative: mock BIOFILTER_POSITIONS with a stub process in CI. Built 2026-12-02; Biofilter 2.4.3 annotates rsID+gene for 8 key panel variants. Stock Biofilter 2.4.3 crashes with apsw>=3.54 (current pip default) on any knowledge DB: containers must pin apsw<3.45 (3.39-3.44 tested OK).", verified="y")

d(dataset_id="REF_GWAS_CATALOG", name="NHGRI-EBI GWAS Catalog associations",
  description="Full associations download (Plink_Clump wgets it at run time) / trait-filtered EFO subset for replication",
  data_category="GWAS/ExWAS sumstats", file_formats="tsv (zip)", genome_build="GRCh38", ancestries="mixed",
  current_status="exists in repo", current_location="release ref-gwas-catalog-v1",
  strategy="public subset", source_url="https://ftp.ebi.ac.uk/pub/databases/gwas/releases/2026/11/19/gwas-catalog-associations_ontology-annotated-full.zip (release 2026-11-19; ontology-annotated = API v1.0.2 layout)",
  license="EMBL-EBI Terms of Use (associations file is not CC0; no redistribution restriction, attribution expected); sumstats CC0", redistributable="yes", full_size_approx="70 MB zip (750 MB tsv, 1,206,717 rows)", test_size_approx="4.8 MB (35,678 rows; zip 2.2 MB + tsv.gz 2.6 MB)",
  storage="shared test-data repo release asset", ci_tier="core",
  build_recipe="datasets/ref-gwas-catalog/build.sh: keep rows whose every CHR_ID/CHR_POS is in regions.bed R1-R7 or a chr22 HapMap3 backbone position; chr-prefix CHR_ID; ship as single-TSV zip (drop-in for the downloaded zip) + bgzipped tsv. Pipelines need a param pointing the lookup at the local file instead of wget",
  feasibility="high", blocker="n", notes="Plink_Clump split_gwas_catalog_rows.py checked against the zip (2026-12-02). A live wget in CI is flaky and slow; make the URL a param", verified="y")

d(dataset_id="REF_GTEX_PREDICTDB_MODELS", name="GTEx v8 PredictDB models + covariances (MASHR eQTL + sQTL; elastic net in production)",
  description="Per-tissue .db weights (+ .txt.gz covariances for S-PrediXcan). PrediXcan pipeline uses elastic net eQTL (48 tissues); twas_swas plans MASHR eQTL+sQTL+covariance for 3 tissues",
  data_category="QTL/model weights", file_formats="sqlite .db; txt.gz", genome_build="GRCh38 (varID chr_pos_ref_alt_b38)", ancestries="EUR-majority",
  current_status="exists in repo", current_location="release ref-gtex-predictdb-models-v1",
  strategy="public subset", source_url="https://zenodo.org/records/3518299 (MASHR, used); https://zenodo.org/records/3519321 (elastic net, not used)",
  license="CC BY 4.0 (Zenodo record licence; predictdb.org); cite Barbeira et al. 2021 Genome Biol 22:49", redistributable="yes",
  full_size_approx="MASHR eqtl 262 MB, sqtl 669 MB, cov 35+12 MB; EN eqtl 2.9 GB, sqtl 4.8 GB, cov 10+8.9 GB", test_size_approx="480 KB (gtex_v8_mashr_panel.tar.gz) + 2.7 KB manifest: 3 tissues (Whole_Blood, Liver, Adipose_Subcutaneous) x MASHR eQTL + sQTL dbs + per-tissue covariances + S-MultiXcan covariances, R1-R7 only",
  storage="shared test-data repo release asset", ci_tier="extended",
  build_recipe="build.sh: fetch the Zenodo 3518299 MASHR tars + S-MultiXcan covariances (size + md5 checked); keep 3 tissues; keep genes whose weights all lie in regions.bed R1-R7 (whole upstream models, sqlite schema + indexes copied, rows sorted, VACUUM); filter the per-tissue and S-MultiXcan covariances to those genes / panel variants; deterministic tarball in upstream layout eqtl/mashr, sqtl/mashr. Elastic-net models (Zenodo 3519321) not built: same schema, MASHR covers the real-format check.",
  feasibility="high", blocker="n", notes="Decision D12. Panel R1-R7, not chr22. varID chr<N>_<POS>_<REF>_<ALT>_b38 maps to core fixture IDs by _->: and dropping _b38 (192/194 Whole_Blood weights match core-1kg-hg38-panel-geno-v1). Zenodo blocks some networks (403): build on a GitHub runner. Core tests still use SYN_PREDIXCAN_FIXTURE. Recipe in datasets/ref-gtex-predictdb-models (build.sh).", verified="y")

d(dataset_id="REF_MSIGDB", name="MSigDB gene sets (GMT)",
  description="Hallmark, GO:BP, Reactome, C2, C3 (TFT, MIR), BioCarta in GMT/MAGMA set format",
  data_category="gene sets/pathways", file_formats="gmt; MAGMA set-annot (txt); tsv", genome_build="n/a", ancestries="n/a",
  current_status="exists in repo", current_location="release ref-msigdb-v1", strategy="public subset",
  source_url="https://data.broadinstitute.org/gsea-msigdb/msigdb/release/2026.2.Hs/ (MSigDB v2026.2.Hs) + Ensembl 113 entrez xref/GTF",
  license="CC BY 4.0 (MSigDB); KEGG_LEGACY, KEGG_MEDICUS, BioCarta and ST_ sets excluded, never downloaded", redistributable="yes",
  full_size_approx="~30-40 MB all; Hallmark ~50 KB", test_size_approx="0.6 MB (40 files incl. NOTICE + SHA256SUMS; 599,479 bytes)",
  storage="shared test-data repo release asset", ci_tier="core",
  build_recipe="datasets/ref-msigdb/build.sh: Hallmark (all 50) + top 20 sets per sub-collection (c2.cgp, c2.cp.pid [7], c2.cp.reactome, c2.cp.wikipathways, c3.mir, c3.tft, c5.go.bp) with >=2 R1-R7 protein-coding genes and <=200 members, full membership; merged c2.all/c3.all; 5 synthetic NFTK_NULL sets + 5 synthetic BIOCARTA_NFTK_SYNTH stand-ins (hash-ranked); GMT symbols + entrez + MAGMA set-annot; byte-identical rebuild (--verify)",
  feasibility="high", blocker="n", notes="Decision D13. Shared by gene_enrichment_magma and pathway_enrichment. BioCarta in the pathway_enrichment config is served by synthetic BIOCARTA_NFTK_SYNTH_* sets; no KEGG in CI (configs that list KEGG need another collection). Redistributed: CC BY collections only, attribution in NOTICE.txt. Verified: rebuild byte-identical 2026-12-02", verified="y")

d(dataset_id="REF_SMR_BESD", name="SMR BESD QTL summary data (pQTL / mQTL / eQTL)",
  description="BESD (.besd/.esi/.epi) for SMR/HEIDI; planned Fenland pQTL (PWAS) and McRae/Hatton blood mQTL (mSMR)",
  data_category="QTL/model weights", file_formats="besd/esi/epi", genome_build="mostly GRCh37 upstream", ancestries="EUR",
  current_status="missing", current_location="(labels only in configs/pwas.yaml, msmr.yaml)",
  strategy="toy-built-from-public", source_url="https://yanglab.westlake.edu.cn/software/smr/ (westra_eqtl_hg19 10.8 MB; LBC_BSGS_meta_lite 252 MB; GTEx V8 lite 530 MB)",
  license="SMR binary MIT; data licences mostly not stated", redistributable="unclear",
  full_size_approx="10 MB - 4 GB per resource", test_size_approx="toy BESD <1 MB",
  storage="in pipeline repo", ci_tier="core",
  build_recipe="Simulate a chr22 .esd per probe (cis-QTLs on fixture SNPs, some causal shared with CORE_SIM_SUMSTATS) -> smr --make-besd. Extended: lift a slice of a public BESD to GRCh38",
  feasibility="high", blocker="n", notes="SMR ships no example data. Fenland is not on the SMR page; source TBD. Upstream build hg19 needs liftover", verified="y")

d(dataset_id="REF_POPCORN_SCORES", name="Popcorn cross-population LD scores",
  description="Popcorn cross-ancestry (e.g. EUR-AFR) scores computed from reference genotypes",
  data_category="LD reference panel", file_formats="Popcorn score file", genome_build="GRCh38 (if computed from fixture)", ancestries="EUR;AFR (EAS in upstream test)",
  current_status="missing", current_location="", strategy="toy-built-from-public",
  source_url="https://github.com/brielin/Popcorn (test/ dir: EUR/EAS ref bfiles + test sumstats ~22 MB)",
  license="GPLv3 (per README; no licence file)", redistributable="unclear", full_size_approx="precomputed EUR-EAS on Dropbox (hundreds of MB)", test_size_approx="<5 MB",
  storage="in pipeline repo", ci_tier="core",
  build_recipe="popcorn compute on CORE_1KG_HG38_PANEL_GENO EUR+AFR (minutes); or reuse the upstream test/ dir for a smoke test",
  feasibility="high", blocker="n", notes="Python port has old pinned dependencies; container needed", verified="y")

d(dataset_id="REF_SCRNA_ATLAS", name="Single-cell reference atlas (h5ad) for scDRS",
  description="Tendon/musculoskeletal scRNA atlas, not yet chosen (atlas: null)",
  data_category="single-cell reference", file_formats="h5ad", genome_build="n/a", ancestries="n/a",
  current_status="missing", current_location="", strategy="public subset",
  source_url="scDRS toy: https://github.com/martinjzhang/scDRS (scdrs/data/toydata_mouse.h5ad, 597 KB); Tabula Sapiens figshare 14267219",
  license="MIT (scDRS toy); CC BY 4.0 (Tabula Sapiens)", redistributable="yes",
  full_size_approx="Tabula Sapiens 47 GB total; smallest tissue ~1.5 GB", test_size_approx="toy 597 KB; subsampled 2k cells 5-20 MB",
  storage="in pipeline repo", ci_tier="core",
  build_recipe="Core: scDRS toydata. Extended: subsample a Tabula Sapiens tissue (e.g. muscle) to 2k cells x relevant genes with scanpy",
  feasibility="high", blocker="n", notes="Module feasibility is not confirmed yet", verified="y")

d(dataset_id="REF_MR_EXPOSURE_GWAS", name="MR exposure/outcome GWAS instruments",
  description="Exposure and outcome sumstats for nominated traits (from LDSC rg)",
  data_category="GWAS/ExWAS sumstats", file_formats="tsv", genome_build="GRCh38", ancestries="EUR;AFR",
  current_status="missing", current_location="", strategy="public subset",
  source_url="NHGRI-EBI GWAS Catalog harmonised summary statistics https://www.ebi.ac.uk/gwas/downloads/summary-statistics ; Open Targets Platform/Genetics https://platform.opentargets.org/downloads",
  license="GWAS Catalog: CC0 for most deposited sumstats (check each study); Open Targets: CC0", redistributable="yes", full_size_approx="hundreds of MB per study", test_size_approx="<1 MB",
  storage="in pipeline repo", ci_tier="core",
  build_recipe="Pick two CC0 studies (exposure + outcome) from the GWAS Catalog harmonised files (or Open Targets), slice to the shared chr22 window and the columns MR needs, record the study accessions in PROVENANCE.md. Optional: a simulated pair from CORE_1KG with a known causal effect for exact-value asserts",
  feasibility="high", blocker="n", notes="No account needed (unlike OpenGWAS, whose 14-day tokens and rate-limit IP blocks rule it out). Real sumstats from these public databases are fine for any sumstats fixture", verified="n")
d(dataset_id="REF_PHECODE_DEFINITIONS", name="Phecode descriptions/categories and ICD->phecode maps",
  description="PHENO, DESCRIPTION, CATEGORY CSV for SAIGE PheWAS plots/report; ICD9/ICD10-CM->phecode maps (1.2 and X) for making phecode inputs",
  data_category="EHR/OMOP tables", file_formats="csv", genome_build="n/a", ancestries="n/a",
  current_status="exists only on LPC", current_location="LPC (path in the private site repo); real data: datasets/ref-phecode-definitions/DOWNLOAD.md; CI stand-in pheno_descriptions_categories.csv in release syn-saige-extdata-pheno-v1",
  strategy="synthetic", source_url="https://github.com/PheWAS/PhecodeX (6c5c6f7); https://github.com/PheWAS/PheWAS data/pheinfo.rda (eae96fa); https://phewascatalog.org",
  license="PhecodeX: no licence; PheWAS R package: GPL-3", redistributable="no", full_size_approx="PhecodeX ~3.4 MB", test_size_approx="0 (instructions only; CI stand-in in SYN_SAIGE_EXTDATA_PHENO, <1 KB)",
  storage="instructions only", ci_tier="core",
  build_recipe="datasets/ref-phecode-definitions/build.sh <phecodeX_R_labels.csv | pheinfo.rda> [--prefix] -> PHENO,DESCRIPTION,CATEGORY; CI uses the toy stand-in from syn-saige-extdata-pheno",
  feasibility="high", blocker="n", notes="Decision D23. CI strategy: synthetic stand-in (toy CSV); real data instructions only", verified="y")

d(dataset_id="REF_SEX_SPECIFIC_CODE_LISTS", name="Sex-specific phecode/ICD lists",
  description="phecode12, phecodeX v1.1, ICD-10-CM FY2025, ICD-9-CM v32 sex-restriction YAMLs (phenotyping) and plain-text sex-specific pheno lists (SAIGE/Plink2 sex_specific_pheno_file)",
  data_category="EHR/OMOP tables", file_formats="yaml; txt; tsv", genome_build="n/a", ancestries="n/a",
  current_status="exists in repo", current_location="release ref-sex-specific-code-lists-v1 (source YAMLs: phenotyping community/sex_specific/)",
  strategy="public full", source_url="https://github.com/PMBB-Informatics-and-Genomics/pmbb-nf-toolkit-phenotyping/tree/8bbec64932ec2a32c9c20d7045d7c3da640cc6ee/community/sex_specific (+ PhecodeX 6c5c6f7 phecodeX_R_sex.csv, PheWAS eae96fa sex_restriction.RData, CMS ICD-10-CM FY2025 order file, CMS ICD-9-CM v32, at build time)",
  license="YAMLs MIT (ours); lists are code identifiers only (ICD public domain; phecode IDs taken from our YAMLs); PhecodeX/PheWAS files used at build time only, not published", redistributable="yes",
  full_size_approx="<200 KB", test_size_approx="260 KB (12 files + SHA256SUMS)", storage="shared test-data repo release asset", ci_tier="core",
  build_recipe="datasets/ref-sex-specific-code-lists/build.sh: copy the 4 phenotyping YAMLs; expand their glob keys against each vocabulary's full code set into sex_specific_<v>.pheno_list.txt (for sex_specific_pheno_file) + .codes.tsv; counts checked against YAML headers",
  feasibility="high", blocker="n", notes="Decision D22. phecodeX 305, phecode12 143, ICD-10-CM 4,476, ICD-9-CM 2,088 sex-specific codes. Overlap between phenotyping and the association pipelines", verified="y")

d(dataset_id="REF_BRAVA_ICD10_DEFINITIONS", name="BraVa / advanced coded phenotype definitions",
  description="~220 ICD-10 phenotype definitions (community/advanced_coded.yaml) and BraVa include/exclude lists (brava-phenotypes.tsv)",
  data_category="EHR/OMOP tables", file_formats="yaml; tsv", genome_build="n/a", ancestries="n/a",
  current_status="exists in repo", current_location="pmbb-nf-toolkit-phenotyping community/advanced_coded.yaml; biobanks/PMBB/brava-phenotypes.tsv (excluded from publish)",
  strategy="public full", source_url="Backman et al. 2021 doi:10.1038/s41586-021-04103-z", license="published definitions (code lists)", redistributable="yes",
  full_size_approx="<100 KB", test_size_approx="<100 KB", storage="in pipeline repo", ci_tier="core",
  build_recipe="Keep; move brava-phenotypes.tsv out of biobanks/PMBB into community/ if it has no PMBB-specific content", feasibility="high", blocker="n", notes="", verified="n")

d(dataset_id="REF_EVENT_MASK_ICD10", name="Obstetric event-mask ICD-10 lists",
  description="ICD-10 code lists with trimester windows for EVENT_MASK",
  data_category="EHR/OMOP tables", file_formats="yaml", genome_build="n/a", ancestries="n/a",
  current_status="exists in repo", current_location="pmbb-nf-toolkit-phenotyping community/event_mask.yaml; biobanks/PMBB/event_mask.yaml",
  strategy="public full", source_url="(curated in-house from ICD-10-CM)", license="ours; ICD-10-CM public domain", redistributable="yes",
  full_size_approx="<50 KB", test_size_approx="<50 KB", storage="in pipeline repo", ci_tier="core", build_recipe="Keep", feasibility="high", blocker="n", notes="", verified="n/a")
