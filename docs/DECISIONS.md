# Decisions

One entry per decision: what, the options, why, date. Newest last. See `docs/BUILD_PLAN.md` for when to add one.

## D1 — Region panel instead of one chr22 window (2026-12-02, Zach + Claude)

**Decision:** the core fixtures cover seven 1 Mb-bin-aligned regions (PCSK9, APOB, TCF7L2, LDLR, APOE, APOL1, PNPLA3) plus a chr22 HapMap3 backbone. Table and checks in `BUILD_PLAN.md` § D1.

**Options considered:** (a) one 1–10 Mb chr22 window, as the inventory first proposed; (b) a panel of well-known regions on several chromosomes.

**Why (b):** a single chr22 window can't cover the cases the pipelines need to test together: rare LoF and ClinVar-dense lipid genes (LDLR, APOB, PCSK9 aren't on chr22), a strong non-coding signal (TCF7L2), a multi-SNP haplotype (APOE), ancestry-specific variants including an indel (APOL1 G1/G2). Well-known genes also make test output easy to sanity-check by eye. Earlier test data didn't settle it: the VEP test VCFs are thin genome-wide, and the SAIGE gene PheWAS example only names BSN, TCF7L2 and APOE in a comment. The chr22 backbone keeps LDSC, GRM and PC steps working, which need many spread-out SNPs.

**Cost:** per-chromosome references (PRS-CSx LD blocks, LD scores) cover 5 chromosomes instead of 1; inventory IDs containing `CHR22` get renamed. The agent checks gene coordinates against Ensembl 113 and may adjust regions within the rules in `BUILD_PLAN.md`.

## D1.1 — Panel regions kept as planned; check numbers (2026-12-02, agent, BUILD_PLAN step 1)

**Decision:** keep R1–R7 exactly as in BUILD_PLAN § D1 (11 Mb in total). Written to `datasets/_common/regions.bed`; rebuilt by `datasets/_common/build_panel.sh`, checks in `datasets/_common/panel_checks.md`.

**Options considered:** (a) keep as planned; (b) narrow R2 to 21–22 Mb (APOB lies wholly in that bin) and R5 to 44–45 Mb to save size. The plan allows widening or dropping/replacing a region, not narrowing. Every check passes as planned, and the size budget is checked at step 3, so (a). If step 3 goes over budget, narrowing R2/R5 is the first option to consider.

**Anchor genes, Ensembl 113 (1-based, inclusive):** PCSK9 chr1:55,039,445-55,064,852; APOB chr2:21,001,429-21,044,073; TCF7L2 chr10:112,950,247-113,167,678 (spans the 112 and 113 Mb bins, so R3 needs both); LDLR chr19:11,089,418-11,133,820; TOMM40 chr19:44,890,569-44,903,689, APOE 44,905,791-44,909,393, APOC1 44,914,247-44,919,349; APOL1 chr22:36,253,071-36,267,530, MYH9 36,281,280-36,388,010; PNPLA3 chr22:43,923,792-43,964,488, SAMM50 43,955,442-44,010,531. All lie inside their bins.

**Check numbers** (Ensembl 113; ClinVar 2026-11-22; GWAS Catalog 2026-11-19; 1000G 30x restricted to the 500 samples, records with AC > 0):

| Region | Protein-coding genes | ClinVar P/LP sites (top genes) | GWAS p<5e-8 SNPs | GTEx v8 eGenes | 1000G records (SNV / indel / multiallelic positions) |
|---|---|---|---|---|---|
| R1 PCSK9 | 3 | 41 (BSND 22, PCSK9 18) | 166 | 3 | 16,458 (14,361 / 2,083 / 401) |
| R2 APOB | 10 | 284 (APOB 271) | 531 | 6 | 31,770 (27,479 / 4,247 / 847) |
| R3 TCF7L2 | 12 | 60 (NRAP 26, TCF7L2 19) | 461 | 6 | 31,172 (26,238 / 4,900 / 1,037) |
| R4 LDLR | 34 | 2,486 (LDLR 1,995) | 360 | 18 | 18,422 (14,580 / 3,816 / 880) |
| R5 APOE | 73 | 607 (ERCC2 267) | 1,317 | 37 | 36,147 (28,663 / 7,426 / 1,638) |
| R6 APOL1 | 15 | 121 (MYH9 77) | 219 | 9 | 18,336 (15,289 / 3,015 / 666) |
| R7 PNPLA3 | 14 | 5 (MCAT 3) | 201 | 8 | 18,221 (15,257 / 2,936 / 601) |
| **Panel** | **161** (≥ 20) | **3,604** (≥ 50) | **3,255** (≥ 5) | **7 regions** (≥ 3) | indels **28,423** (≥ 50), multiallelic positions **6,070** (≥ 1) |

Every region has a gene with ≥ 5 P/LP variants or a GWAS hit (R7 passes on GWAS only: PNPLA3 rs738409). Backbone: 47,553 chr22 SNPs (≥ 10,000). All checks pass.

**Key variants present in the 500-sample subset** (AC / AN = 1,000): PCSK9 R46L rs11591147 chr1:55,039,974 G>T AC 5; Y142X rs67608943 chr1:55,046,549 C>G AC 1; C679X rs28362286 chr1:55,063,542 C>A AC 4; TCF7L2 rs7903146 chr10:112,998,590 C>T AC 223; APOE rs429358 chr19:44,908,684 T>C AC 129, rs7412 chr19:44,908,822 C>T AC 62; APOL1 G1 rs73885319 chr22:36,265,860 A>G AC 56 and rs60910145 chr22:36,265,988 T>G AC 56; APOL1 G2 rs71785313 chr22:36,265,995 AATAATT>A AC 31; PNPLA3 rs738409 chr22:43,928,847 C>G AC 307.

**Notes for steps 2–3:** the 30x phased panel stores multiallelic sites as several biallelic records at the same position (that is what "multiallelic positions" counts), and it also contains SVs with symbolic alleles (e.g. `<DUP>` at chr22:36,216,892). The genotype build should decide explicitly whether to keep or drop symbolic SVs. The VCF header declares `AC` as `Number=1`, so bcftools warns `AC should be declared as Number=A`; harmless.

## D1.2 — No chrX region (2026-12-02, agent)

**Decision:** no chrX non-PAR region in the panel.

**Why:** `inventory/usage.csv` has no main-path use of chrX or sex chromosomes. The only sex-related rows are `REF_SEX_SPECIFIC_CODE_LISTS` (phenotype code lists, `optional-edge-case`), which need no chrX genotypes. In the pipeline repos, every example `chromosome_list` is autosomal (1–22). Plink2_Score has an `xchr_model` option, but that is an edge case, not the main path. Revisit (and add a 1 Mb chrX bin, as D1 allows) if a pipeline adds chrX handling to its main path.

## D1.3 — Backbone = all biallelic HapMap 3.3 hg38 SNPs on chr22 (2026-12-02, agent)

**Decision:** `backbone_chr22_hm3.bed` = every biallelic PASS SNP on chr22 in the Broad GATK-bundle `hapmap_3.3.hg38.vcf.gz` (public Google bucket, remote tabix): **47,553 SNPs**. No MAF filter at this stage. The genotype build intersects with 1000G and applies its own filters.

**Options considered:** (a) the LDSC `w_hm3.snplist` / `hm3_no_MHC.list.txt` (rsIDs only, need joining to GRCh38 positions). The official Zenodo record (10515792) returns 403 to this network ("unusual traffic") and the old alkesgroup URL is 404. (b) the Broad HapMap 3.3 hg38 VCF, which already has GRCh38 positions, from a stable public bucket, filtered by HapMap MAF ≥ 0.05 (37,200 SNPs) or ≥ 0.01 (44,151); (c) as (b), with no MAF filter.

**Why (c):** it has an official, stable, scriptable source with GRCh38 positions, and it is a strict superset of the LDSC list on chr22. Cross-check against an unofficial public mirror of `w_hm3.snplist` (1,217,311 SNPs): all 17,560 chr22 LDSC SNPs are in (c), but only 17,516 are in the MAF ≥ 0.01 set and 16,621 in the MAF ≥ 0.05 set. So any HapMap3 list built later (`REF_HAPMAP3_B38`, step 6) is fully covered. Size cost is small (about 47k SNPs × 500 samples).

## D1.4 — Sample selection (2026-12-02, agent)

**Decision:** `samples.tsv` = 500 samples: for each superpopulation × sex, 50 samples from the 2,504 phase-3 unrelated set, ranked by `sha256("nftk-panel-v1:<sample>")`. Sex and population come from the 3,202-sample NYGC pedigree file. Sex is written as `male` / `female`.

**Options considered:** (a) `numpy.random.default_rng(seed).choice` per superpopulation; (b) seeded hash ranking; (c) also balancing populations within each superpopulation.

**Why:** (b) gives the same answer on any python/numpy version, which (a) does not promise. Balancing by sex (50/50) helps the sex covariate and sex-stratified tests at no cost. (c) wasn't needed: the random draw covers all 26 populations (8–30 samples each). "Unrelated" = the 2,504 phase-3 set, which is unrelated by design. A check found no parent–child pair inside it in the 3,202 pedigree. All 500 samples are in the 30x phased VCF header (checked by `build_panel.sh`). `male`/`female` was chosen over 1/2 so the file reads without a codebook. Builds map it to PLINK's 1/2.

## D1.5 — Pinned releases for the checks (2026-12-02, agent)

ClinVar **2026-11-22** (`vcf_GRCh38/archive_2.0/2026/clinvar_20261122.vcf.gz`: the newest file in the permanent archive; weekly files in the top folder move there later). GWAS Catalog **2026-11-19** (`releases/2026/11/19/gwas-catalog-associations-full.zip`). Ensembl **113**. Later datasets that use ClinVar or the GWAS Catalog should pin the same releases unless they have a reason to move. If they move, record it.

## D1.6 — PredictDB MASHR check uses GTEx v8 eGenes as a proxy (2026-12-02, agent)

**Decision:** the D1 check "a GTEx v8 PredictDB MASHR model gene in ≥ 3 regions" was run against GTEx v8 significant eGenes (Whole_Blood + Liver, GTEx portal API). Result: eGenes in **all 7** regions (3–37 per region).

**Why:** the MASHR models are only on Zenodo (record 3518299; the predictdb.org page links there), and Zenodo returns 403 to this network. MASHR models exist for genes with a fine-mapped eQTL in GTEx v8, so they track significant eGenes closely. With 3+ eGenes in every region, the ≥ 3-region bar is met by a wide margin. **Follow-up:** step 9 (`REF_GTEX_PREDICTDB_MODELS`) must fetch the MASHR tar anyway, probably on a GitHub runner. Confirm the gene count per region there and record it.
