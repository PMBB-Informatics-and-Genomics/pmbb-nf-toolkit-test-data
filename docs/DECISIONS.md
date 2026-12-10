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

## D2 — Shared 1000G 30x panel subset: one cached VCF (2026-12-02, agent, BUILD_PLAN step 2)

**Decision:** `datasets/_common/fetch_1kg_panel.sh` writes one bgzipped, tabix-indexed VCF, `datasets/_common/cache/1kg_panel/1kGP_30x_panel500.vcf.gz`, that every genotype-based dataset starts from. It holds the 500 `samples.tsv` samples (in that file's order), with the panel regions R1–R7 (all variant types) plus the chr22 HapMap3 backbone (SNP records only). Record counts and a content hash are committed in `datasets/_common/1kg_panel.manifest.tsv`, and `--verify` rebuilds into a temp dir and diffs against it.

**Choices and why:**
- **Remote access.** For R1–R7 the script runs `bcftools view -R` on the remote indexed files, which reads only the indexed chunks (seconds per region). The backbone has 47k SNPs spread across all of chr22. A remote `-R` with that many positions would make tens of thousands of range requests, so the script streams the chr22 file once (446 MB) with `-T`. It takes about 8 minutes in all.
- **Region overlap = POS.** `--regions-overlap pos` keeps a record only if its POS is inside a region. The default (record overlap) also pulls in SVs that start upstream and span into a region (e.g. a `<DUP>` at chr22:36,216,892 for a query at 36,265,850), which would put coordinates outside `regions.bed`.
- **Multiallelics and indels kept.** The source stores multiallelic sites as split biallelic records. They stay that way: 6,463 positions with more than one record and 28,423 indel records. Step 3 decides whether to merge them (`bcftools norm -m+`) for any format.
- **Symbolic SVs kept (236 records, e.g. `<DEL>`, `<DUP>`, `<INS>`, `<INV>`), for step 3 to decide.** The downloader is the raw shared subset. Dropping them is one `bcftools view -e 'ALT~"<"'` downstream, whereas getting them back would need another download.
- **Backbone = SNP records at HapMap3 positions outside R6/R7.** Positions inside R6/R7 are already covered by the region pass with every variant type, so the two parts don't overlap and `bcftools concat -a` merges them with no duplicates. Of the 47,553 backbone positions, **46,404** have a SNP record that is polymorphic in the 500 samples. Allele matching against HapMap is left to step 3, which applies its own MAF filter.
- **AC = 0 records dropped** (`bcftools view -c1` after the sample subset). They are monomorphic in our samples and useless to every fixture. This matches the step-1 check counts: the per-region record counts are the same as D1.1 (R1 16,458 … R7 18,221).
- **INFO cleaned.** Only `CM` (the interpolated cM position, useful as a genetic map) is kept. `AC`/`AN`/`AF` are recomputed on the 500 samples with `+fill-tags`, which also fixes the upstream `AC` `Number=1` header. The 40+ population AC/AF/AN tags describe the full 3,202-sample panel and would be wrong for the subset, so they are dropped. The ID column is kept as in the source (`22:36265860:A:G`, without `chr`). Step 3 sets IDs for the fixture.
- **Determinism.** Every bcftools call runs with `--no-version`, so there are no command-line or date header lines and no local paths. The content hash is the sha256 of the decompressed VCF text, not the `.gz` bytes, which can change with the htslib version.

**Result:** 214,179 records × 500 samples: 185,520 SNVs, 28,423 indels, 236 symbolic SVs. 16.7 MB bgzipped. Per part: chr1 16,458; chr2 31,770; chr10 31,172; chr19 54,569; chr22 regions 36,557; chr22 backbone 43,653.

## D3 — Core genotype fixture: variant set, formats, layout (2026-12-02, agent, BUILD_PLAN step 3)

**Decision:** `datasets/core-1kg-hg38-panel-geno/build.sh` builds one variant set from the shared subset (D2) and writes it in every format; release `core-1kg-hg38-panel-geno-v1`. Inventory `CORE_1KG_HG38_CHR22_GENO` renamed to **`CORE_1KG_HG38_PANEL_GENO`** (both `inventory/src/*_rows.py`). The same release serves `REF_1KG_HG38_PLINK` in CI through its per-superpopulation tarball. Details in the dataset's `PROVENANCE.md`.

**Choices and why:**
- **Symbolic SVs dropped** (236 records). PLINK/BGEN can't represent `<DEL>`/`<DUP>`/… usefully and no pipeline main path needs them.
- **Split multiallelics kept as biallelic records** (3,976 positions with > 1 record), not merged with `bcftools norm -m+`. PLINK 1 can't hold multiallelic records, and every format should carry the same records with the same IDs. The multiallelic-site case is still covered (several ALT alleles at one position, unique IDs).
- **Size budget forced a frequency floor in R1–R7.** With every SNV/indel kept (213,943 records), the main formats alone were ~116 MB; keeping MAC ≥ 2 was still ~95 MB before the per-superpopulation split. Options: (a) narrow R2 to 21–22 Mb and R5 to 44–45 Mb (the D1.1 fallback); (b) a minor-allele-count floor; (c) compress the PLINK 1 files into a tarball. Chose (b) **MAC ≥ 3 in R1–R7**: it keeps `regions.bed` unchanged (other datasets are being built against it in parallel, and narrowing would drop genes such as ERCC2), keeps 37,600 rare variants (MAC 3–9) for burden tests, and keeps the ancestry-pattern rare LoF PCSK9 C679X (AC 4, AFR) and R46L (AC 5). Lost: singletons/doubletons, including PCSK9 Y142X (AC 1). (c) was rejected because flat `.bed` files can be passed to pipelines straight from `gh release download`.
- **Backbone = HapMap3 SNPs with REF/ALT matching HapMap and MAF ≥ 0.01** in the 500 samples: 40,660 SNPs (71 of the 40,731 MAF ≥ 1% SNP records fail the allele match). LDSC/GRM/PCs use common SNPs only.
- **IDs `chr<N>:<POS>:<REF>:<ALT>`** in every format (`bcftools annotate --set-id '%CHROM:%POS:%REF:%FIRST_ALT'`), matching the inventory recipe and pipeline `ID_CHR:POS:REF:ALT` columns. Longest allele 193 bp (`--new-id-max-allele-len 1000`). No rsIDs.
- **Samples:** FID = IID = 1000G ID (`--double-id`), PLINK sex 1/2 from `samples.tsv`, `samples.tsv` order. INFO dropped from `.pvar`/VCF (AF etc. would be wrong in any subset).
- **Formats:** pgen (master) → bed, bgen 1.2 8-bit REF-first + `.sample` + `.bgi` (bgenix, added to `environment.yml`; SAIGE step 2 needs the index), VCF with `GT:DS` (`vcf-dosage=DS-force`, since hard calls carry no dosage otherwise). All one file per format covering all chromosomes. No per-chromosome split of the all-sample files (budget; one `plink2 --chr` call).
- **Per-superpopulation split** = the post-GWAS LD reference layout `{ANC}/{ANC}.chr{N}.snp.biallelic.dedup.{bed,bim,fam}` (SNPs, single-record positions, MAC ≥ 1 within the superpopulation), shipped as one deterministic tarball because release assets are flat and the layout needs directories.
- **Reproducibility:** byte-identical rebuilds. The two non-deterministic bits were handled: plink2's `##fileDate` VCF line is removed, and the `.bgi` Metadata row (path, mtime, creation time) is normalised with sqlite + `VACUUM`. `build.sh --verify` diffs a fresh build against `SHA256SUMS`.
- **Inventory status:** `current_status = exists in repo` (the closest allowed value; the release belongs to this repo) and `current_location = release <tag>`. Later datasets should do the same.

**Result:** 135,665 variants × 500 samples (115,570 SNVs, 20,095 indels; regions 95,005, backbone 40,660). All assets 83 MB (budget ≤ 100 MB).

## D4 — GWAS Catalog slice: file, slice rule, licence (2026-12-02, agent, BUILD_PLAN step 6)

**Decision:** `datasets/ref-gwas-catalog/build.sh` slices the NHGRI-EBI GWAS Catalog release **2026-11-19**, **ontology-annotated** associations file (`gwas-catalog-associations_ontology-annotated-full.zip`, sha256-pinned), to the panel. The result is release `ref-gwas-catalog-v1`: `ref_gwas_catalog_panel.zip` (one TSV member) + `.tsv.gz` + `.manifest.tsv`, 35,678 rows, 4.8 MB.

**Choices and why:**
- **Ontology-annotated file (38 columns), not the plain 34-column `associations-full.zip`** that `build_panel.sh --check` cached. Plink_Clump downloads API `associations/v1.0.2`, and its scripts need `MAPPED_TRAIT`, `MAPPED_TRAIT_URI` and `STUDY ACCESSION`. Only the ontology-annotated file has them.
- **Slice rule:** a row is kept if **every** mapped position is inside R1–R7 or equals a chr22 HapMap3 backbone position. Options considered:
  - (a) R1–R7 only (29,856 rows): no catalog hits for clumps on the backbone.
  - (b) R1–R7 + backbone positions (35,678 rows): chosen.
  - (c) R1–R7 + all of chr22 (about 43k rows): breaks the repo rule that coordinates stay inside the panel, and adds about 5 MB.
  - Multi-SNP rows (30) are kept only when all their positions are in the panel. Rows with no position are dropped.
- **`CHR_ID` is `chr`-prefixed** (`22` → `chr22`, `22;22` → `chr22;chr22`), per the repo convention. The Plink_Clump lookup strips `chr`, so it reads both. Every other column, the header and the row order are unchanged.
- **Two formats:**
  - a single-member zip with fixed metadata (deterministic), so the existing "read the downloaded zip" code works unchanged;
  - a bgzipped TSV for other tools.
  - Both are about 2 MB, so shipping both costs little.
- **Licence verified (2026-12-02):** the GWAS Catalog about/FAQ pages say the catalog content is under the EMBL-EBI Terms of Use. CC0 applies only to summary statistics. So the inventory's "CC0?" does not hold for this file. The Terms of Use put no restriction on redistribution and ask for attribution, and no account is needed to download the file, so publishing a subset is allowed. Citation is in PROVENANCE.md.
- **Size:** 4.8 MB. The inventory guessed about 1 MB for a chr22 or few-trait slice. The APOE region alone has 16,843 rows. Still far under budget, so I kept every row rather than filtering by trait.

**Result:** 35,678 rows from 9,868 studies; 31,914 with p ≤ 5e-8. Rows per part: R1 1,924; R2 3,870; R3 2,222; R4 2,853; R5 16,843; R6 531; R7 1,613; backbone 5,822. Rebuilds are byte-identical (`--verify`).

## D5 — Gene coordinate references: Ensembl 113 tables + NCBI MAGMA gene loc (2026-12-02, agent, BUILD_PLAN step 6)

**Decision:** two releases. `ref-ensembl-gene-coords-v1` (REF_ENSEMBL_GENE_COORDS) is built from the Ensembl 113 GTF. `ref-ncbi-gene-loc-v1` (REF_NCBI_GENE_LOC) is built from the NCBI RefSeq annotation release GCF_000001405.40-RS_2024_08 feature table. Both are sliced to the same gene set rule and are byte-reproducible (`build.sh --verify`).

**Choices and why:**
- **Gene set = genes whose span overlaps R1-R7 or the chr22 backbone span** (chr22:15,293,368-50,794,690, first to last backbone SNP). This uses overlap, not containment, and genes keep their real coordinates: 14 Ensembl genes and 4 NCBI genes cross a region boundary. Clipping would invent coordinates, and dropping them would lose genes whose variants are in the fixture. Including the whole backbone span gives MAGMA and nearest-gene annotation genes across chr22 (backbone SNP density is about 1 per 750 bp).
- **Ensembl: all biotypes** (2,062 genes, 579 protein-coding), like the production BioMart export. **NCBI: protein-coding only, Primary Assembly chromosomes** (564 genes), like MAGMA's own NCBI38 file.
- **Ensembl release 113 only.** Production SAIGE/ExWAS used release 111 and post-GWAS used 113. 113 matches the VEP cache and the panel checks (the inventory's suggested convergence).
- **Two Ensembl header flavours with identical rows.** The SAIGE ExWAS / ExWAS_Meta flavour is `gene_id chromosome seq_region_start seq_region_end gene_symbol`, read with `sep='\s+'`. The post-GWAS locus_definition flavour is `gene_id chrom start end gene_symbol`. There is also a chr-prefixed, position-sorted, tabix-indexed GTF slice (gene line before its transcripts and exons) for tools that want the GTF. The 859 genes without a gene_name use the gene_id as symbol, so whitespace-split parsing stays at five columns.
- **NCBI source = the RefSeq feature table, RS_2024_08.** It is 8.6 MB, compared with 74 MB for the GFF, and has GeneID, symbol, strand and coordinates in one table. RS_2024_08 is the frozen release closest to Ensembl 113 (Oct 2024). Options were RS_2024_08, the newest RS_2026_11, or MAGMA's aux file. MAGMA's file was rejected because its redistribution terms are unclear. RS_2026_11 was rejected so that both gene models come from the same period.
- **Chromosome names:** the Ensembl tables and GTF are `chr`-prefixed (repo rule). The NCBI `.gene.loc` uses **bare numbers**, an exception: MAGMA 1.10 rejects `chr22` ("chromosome code not recognised"), as tested in the public guarelin/magma image. With bare codes, `magma --annotate` against the core fixture `.bim` (chr stripped) maps 67,884 of 135,665 variants to 544 of 564 genes. The file follows the tool's format because MAGMA is its only consumer.
- **Inventory:** D3 convention (`exists in repo`, `release <tag>`).

**Result:** Ensembl assets are 2.1 MB and the NCBI asset is 22 KB. All anchor genes are present (PCSK9, APOB, TCF7L2, LDLR, APOE/TOMM40/APOC1, APOL1/MYH9, PNPLA3/SAMM50).

## D6 — Simulated phenotypes and covariates (CORE_SIM_PHENO_COVAR) (2026-12-02, agent, BUILD_PLAN step 4)

**Decision:** `datasets/core-sim-pheno-covar/build.sh` + `simulate.py` write one comma-separated `data_csv` (`core_sim_pheno_covar.csv`, id column `IID`, 500 rows in `samples.tsv` order, missing = `NA`), a data dictionary, `truth.tsv` and `sex_specific_phenos.txt`. Release `core-sim-pheno-covar-v1`, 86 KB.

**Choices and why:**
- **Planted causal variants** (all in the core fixture, all ALT = effect allele):
  - APOE e4 `chr19:44908684:T:C` (common, R5)
  - a rare LDLR burden (R4): the 7 variants with minor allele count ≤ 9 (MAF < 1%) in the Ensembl 113 canonical LDLR CDS (ENST00000558518) ± 10 bp. That is 36 alleles in 32 carriers, all with the same effect.
  - APOL1 G1 `chr22:36265860:A:G` (R6; 56 of 200 AFR alleles, absent elsewhere)
  - PNPLA3 I148M (R7)
  - TCF7L2 rs7903146 (R3)
  - APOE e2 rs7412 (for a sex-specific trait)

  This covers the plan's three required cases plus a non-coding signal and a sex-specific trait. The LDLR set is chosen by position, not by VEP consequence, because the VEP cache is a separate, parallel dataset. Three variants are coding and four are splice-region intronic, so `truth.tsv` lists each one and mask-based tests can compute the overlap.
- **Traits:**
  - `y_quant`: genetic terms + AGE + sex + `exp_cont` + 0.4·z(PC1). The PC1 term is deliberate ancestry-correlated confounding, so leaving PCs out shows inflation.
  - `y_quant_null`: noise only.
  - `y_binary`: liability threshold with the top 30% as cases, 150 cases.
  - `y_binary_female`: females only, NA for males, 75 cases.
  - Survival: Weibull proportional hazards (shape 1.5, baseline median 10 years), with Uniform(1, 15)-year censoring and administrative censoring at 12 years; 253 events. Time is in integer days.
  - Exposures: `exp_bin` (P = 0.3, 25 values set to NA, which exercises the `<cohort>__<exposure>` restricted cohorts) and `exp_cont`. Both have planted effects.
- **Effect sizes** were raised from the first draft (APOE e4 0.5→0.8, APOL1 G1 0.8→1.0, LDLR 1.0→1.5) because after PC adjustment (APOE e4, APOL1 and the LDLR carriers are AFR-enriched) the first draft gave p ≈ 1e-3. In v1, every y_quant planted term has p < 5e-8 in `plink2 --glm` with AGE, sex and PC1–4 (the numbers are recorded in the manifest). N = 500 is small, so tests should assert direction and p < 1e-5, not exact values.
- **Covariates:** SEX uses PLINK 1/2 coding, the same as the `.psam`. Plink_2.0_GWAS `standardize_phenos.py` keeps {1,2} as is, and SAIGE takes it as a categorical covariate. AGE is Uniform(20, 80). PC1–10 come from `plink2 --pca` on the chr22 backbone SNPs outside R6/R7 (MAF ≥ 0.05, `--indep-pairwise 500kb 0.2`, 2,889 SNPs). Each PC's sign is fixed so its third moment is positive.
- **Determinism:** all draws come from numpy's legacy `RandomState(20261202)`, whose streams numpy promises not to change (the newer `Generator` doesn't promise that), in a fixed documented order. Floats are written with fixed decimals, and cases are assigned by rank. Rebuilds are byte-identical, and `--verify` diffs against `SHA256SUMS`.
- **plink2 b1.4 `--export A` counts REF**, not ALT. `simulate.py` reads the counted allele from the column header and converts to ALT counts, and the manifest's glm results are converted to the ALT allele.
- **Split from SYN_COHORT_TABLES:** the inventory description had cohort tables and the related list inside this dataset. They now live in `syn-cohort-tables-v1` (`kg_panel.*`), so every cohort and sample-list table is in one release. This dataset holds only per-sample phenotype, covariate and exposure values.

## D7 — Cohort tables (SYN_COHORT_TABLES): new 1000G set + deduplicated existing set (2026-12-02, agent, BUILD_PLAN step 4)

**Decision:** one release, `syn-cohort-tables-v1` (68 KB), with two sets of files.
- **`kg_panel.*`** is new, for the 500 core samples:
  - `cohorts.csv`: `IID` + `ALL`, `ALL_F`, `ALL_M`, `{ANC}_ALL`, `{ANC}_F`, `{ANC}_M`.
  - `related_samplelist.txt`: 10 IDs.
  - `random_sample_list.txt`: `#FID IID` + 400.
- **`saige_extdata.*`** is the existing set, the tables the current pipeline tests use with the SAIGE example samples:
  - `cohorts.csv` (`IID,POP1,POP2,POP3`) and `cohorts.IND_ID.csv` (the same table with an `IND_ID` id column, used by the SGATE survival tests)
  - `related_samplelist.txt` (13 IDs)
  - `random_sample_list.txt` (777 IDs)

**Options considered:** (a) publish only the new 1000G tables; (b) publish only the deduplicated existing ones; (c) both.

**Why (c):** the inventory recipe says "Keep; add a 1KG-superpop version". The existing files exist as 42 + 6 + 5 + 4 identical copies across the pipeline repos (Plink_2.0_GWAS, the SAIGE family, Plink2_Score). They pair with the SAIGE extdata genotypes (step 11), so one copy here lets those repos delete theirs. The new set pairs with the core fixture and `core-sim-pheno-covar-v1`.

**Details:**
- The existing files are fetched byte for byte from the **public** pipeline repos at pinned commits (plink-2.0-gwas 3fb77ea, saige-family b4d4891, plink2-score 656ffb1; saige-family and plink2-score are MIT) and checked against sha256 values pinned in `build.sh`. They are not copied from any LPC location.
- Cohort names follow the superpopulation × sex pattern of production cohort names. The `_F`/`_M` cohorts serve `sex_strat_cohort_list`.
- **The kg_panel related list is synthetic** (2 per superpopulation, picked by seeded hash). The 2,504 phase-3 set is unrelated by design. KING (`plink2 --make-king-table`) on the panel at 0.0442 only flags cross-superpopulation pairs that share admixture, which are not relatives. Publishing those as "related" would be misleading, and the list only needs to exercise the `related_list` / `--remove` path.
- Sample picks use `sha256("nftk-cohort-v1:<purpose>:<sample>")` ranking within each superpopulation, the same method as D1.4. Rebuilds are byte-identical, and `--verify` checks them.

## D8 — Simulated sumstats: one engine, fixture LD, GWAS-SSF + legacy layout (2026-12-02, agent, BUILD_PLAN step 5)

**Decision:** `CORE_SIM_SUMSTATS_CHR22` is renamed **`CORE_SIM_SUMSTATS_PANEL`** (folder `datasets/core-sim-sumstats-panel`, release `core-sim-sumstats-panel-v1`). It is built together with `SYN_GWAS_SUMSTATS_HM3` (`datasets/syn-gwas-sumstats-hm3`, release `syn-gwas-sumstats-hm3-v1`) from one seeded engine, `datasets/core-sim-sumstats-panel/scripts/simulate_sumstats.py`, using inventory recipe option B (simulate from the core fixture LD). Details are in each dataset's `PROVENANCE.md`.

**Choices and why:**
- **Option B rather than A (running Plink2 GWAS on simulated phenotypes).** Option B works for any N: N is 50k/20k/30k here, while the fixture has 100 samples per ancestry. It also gives exact known h2, rg and causal effects, and does not depend on the step-4 phenotype build running in parallel.
- **Which LD.** R is the LD of each ancestry's 100 core-fixture samples, the same samples the pipelines use as LD reference (the superpopulation LD-ref tarball). Blocks are R1–R7 (as in `regions.bed`) plus the chr22 backbone in 1 Mb bins, with no LD between blocks. The variants for each ancestry are those with MAF ≥ 0.01 in that ancestry: EUR 78,948, AFR 109,616, EAS 69,463.
- **z model.** z = sqrt(N)·(R∘T)s + e, with e = Xsᵀg/sqrt(n). That noise has covariance exactly R, so the null part of z is consistent with the LD reference used for clumping, SuSiE/MESuSiE and LDSC. T = exp(−(d/250 kb)²) tapers the signal term only. Without the taper, chance correlations of ±0.1–0.3 in a 100-sample LD matrix spread a planted z≈22 across a whole 2 Mb block: 3,099 rows reached genome-wide significance in EUR qt1, against 912 with the taper (355 after lowering h2). Options considered:
  - untapered R: unrealistic spread of signal;
  - shrunk or banded R in the noise as well: breaks consistency with the reference;
  - LD from all 3,202 samples: no longer the fixture LD.
- **Traits.**
  - qt1, qt2 (quantitative) and bt1, bt2 (binary; observed scale; case fraction 0.2/0.3, prevalence 0.1/0.05).
  - Polygenic h2 is 0.02 for the quantitative traits and 0.015 for the binary ones, calibrated in EUR. The first try used 0.05/0.03, which gave a mean χ² of about 3.2, too inflated.
  - 1,000 polygenic causal variants. Polygenic rg is qt1–qt2 0.5, with every other pair 0. Effects correlate 0.8 across ancestries.
  - **bt1 = 0.3 × every qt1 effect + its own effects**: a known causal effect for MR.
  - Planted variants at famous loci with their real rsIDs:
    - APOE rs7412 and rs429358 → qt1 (the ε2/ε4 haplotype);
    - PCSK9 R46L → qt1 (rare, EUR only);
    - PNPLA3 rs738409 → qt2;
    - TCF7L2 rs7903146 → bt1 (non-coding);
    - APOL1 G1 and the G2 6 bp deletion → bt2 (AFR-specific: absent from EUR/EAS sumstats).
  - Realized h2, rg and cross-ancestry correlations are shipped in `truth_*.tsv`. Realized EUR rg is qt1–qt2 0.37 and qt1–bt1 0.45.
- **Ancestries.** EUR, AFR and EAS, matching the inventory ("AFR;EUR (+EAS)") and the PRScsx/GWAMA test sets. AMR and SAS are left out because no consumer needs them; the engine can add them.
- **Columns.** The core files follow the toolkit I/O standard v0 (GWAS-SSF names). Its `chromosome` column is **without** a `chr` prefix, as the standard requires, which is an explicit exception to the repo's chr-prefix convention. `variant_id` is the chr-prefixed fixture ID `chrN:POS:REF:ALT`, so it joins to the fixture `.bim`/`.pvar`. `rsid` holds HapMap3 rsIDs plus the curated planted ones, and `NA` otherwise.
- **SYN_GWAS_SUMSTATS_HM3** keeps the legacy layout and file names (`{COHORT}.{bin,quant}_PHENO{1,2}.sumstats.sim.txt.gz`; columns RSID … N_CONTROLS) as a drop-in for the GWAMA_META and PRScsx test configs. Changes from the old files:
  - HapMap3 SNPs of the panel (chr1, 2, 10, 19, 22) instead of 1,000 random SNPs per chromosome on chr21/22;
  - `#CHROM` is chr-prefixed (both pipelines strip it);
  - binary files carry both BETA and OR.
  - AFR/EAS/EUR are exactly the core files restricted to HapMap3 SNPs. POP1/2/3 are extra independent cohorts with EUR/AFR/EAS LD, so a GWAMA meta-analysis of POP1–3 has known truth.
  - This merges the dataset into the core simulation, as its inventory row suggested.
- **No real GWAS Catalog / Open Targets study.** The plan made it optional. A known causal effect and planted variants serve MR and fine-mapping tests better than real data with unknown truth, and catalog lookups use `REF_GWAS_CATALOG` (step 6). One can be added in a `-v2` if a pipeline needs it.
- **Inputs.** The core fixture `bed/bim/fam` is checked against the committed `core-1kg-hg38-panel-geno/SHA256SUMS`. build.sh uses the local build if present, else `gh release download`, else rebuilds the fixture. rsIDs come from HapMap 3.3 hg38 (Broad bundle, remote tabix over R1–R5 + chr22).
- **Determinism.** Seeds are `sha256("nftk-sumstats-v1:<label>")`, one per random stream, so each cohort's noise is independent of which other cohorts are built. BLAS runs single-threaded and floats are written with 4–6 significant digits. Rebuilds are byte-identical (`--verify`).

**Result:** core: 12 files, 21.0 MB. HM3: 24 files, 28.4 MB (EUR 44,515 / AFR 49,574 / EAS 40,410 HapMap3 SNPs). The inventory estimates were 1–5 MB and < 5 MB. The difference is accepted because both are far below runner limits and the plan's ≤ 500 MB per-asset budget, and CI can download single files with `gh release download -p`.

## D9 — REF_GRCH38_FASTA: full-length chr-prefixed contigs, N outside the panel, chr22 whole (2026-12-02, agent, BUILD_PLAN step 6)

**Decision:** `datasets/ref-grch38-fasta/build.sh` builds `ref_grch38_panel.fa.gz` (+ `.fai`, `.gzi`, `.unmasked.bed`, manifest); release `ref-grch38-fasta-v1`, 15.2 MB. Source: Ensembl 113 unmasked (`dna`) per-chromosome FASTA for chr1, chr2, chr10, chr19 and chr22, sha256-pinned. Contigs keep their real GRCh38 lengths and are renamed to `chrN`. Real sequence is kept for R1–R5 and for the whole of chr22; every other base is `N` (`bedtools maskfasta`).

**Options considered:** (a) region slices as separate contigs (`chr19:44000001-46000000`); (b) full-length contigs with `N` outside the panel, as the inventory recipe suggests; (c) as (b), but chr22 masked down to R6/R7 plus small flanks around the backbone SNPs; (d) a `chr`-prefixed file plus a `_nochr` copy for VEP.

**Why (b) with chr22 whole, and no _nochr copy:**
- Usage (`usage.csv`) is VEP `--fasta` (with `--hgvs` always on). It needs coordinates identical to the input VCF, which rules out (a). Other likely uses (`bcftools norm -f` on the core fixture) need the same.
- Runs of `N` cost almost nothing once bgzipped (about 0.2 MB over 680 Mb).
- The backbone's 47k SNPs are spread over chr22. Flanks wide enough for HGVS/normalisation would cover most of the chromosome anyway, so (c) saves little and adds complexity. Whole chr22 costs about 11 MB and stays well under budget.
- VEP 113's `FastaSequence.pm` tries sequence names with and without `chr`, so one `chr`-prefixed file serves both the Ensembl (bare-name) cache and `chr`-prefixed VCFs. That makes (d) unnecessary and keeps the "chr-prefixed everywhere" rule.

**Checks:** 0 REF mismatches (`bcftools norm --check-ref e`) over all 135,665 records of `core-1kg-hg38-panel-geno-v1` and all 57,340 `ref-hapmap3-b38-v1` sites. Rebuilds are byte-identical (`--verify`).

## D10 — REF_HAPMAP3_B38: Broad HapMap 3.3 sites on R1–R7 + chr22, four text layouts (2026-12-02, agent, BUILD_PLAN step 6)

**Decision:** `datasets/ref-hapmap3-b38/build.sh` writes every biallelic PASS SNP of the Broad `hapmap_3.3.hg38.vcf.gz` (the same file and filter as the backbone, D1.3; no MAF filter) that lies inside R1–R7 or anywhere on chr22: 57,340 SNPs, release `ref-hapmap3-b38-v1`, 5.8 MB. The chr22 rows equal `backbone_chr22_hm3.bed` exactly, and the build checks this. Outputs:
- `.bed`: 0-based BED, columns chrom, POS-1, POS, rsID, REF, ALT. Same column order as the legacy `hapmap_phase3_snps_b38.bed`.
- `.range.txt`: chrom, POS, POS, rsID, 1-based.
- `.snplist`: `SNP A1 A2` with A1 = ALT, A2 = REF (LDSC `w_hm3.snplist` layout).
- `.variant_ids.txt`: `chr:pos:ref:alt`.

**Options considered:** (a) the LDSC `w_hm3.snplist`/`hm3_no_MHC.list` (Zenodo 10515792, CC BY 4.0), joined to GRCh38 positions; (b) the Broad HapMap 3.3 hg38 VCF; a single BED vs several layouts; MAF filter or not.

**Why:**
- (b): Zenodo is still blocked for scripted fetches (D1.3). (b) is the source the backbone already uses, has GRCh38 positions, and is a superset of the LDSC list.
- Several layouts: `ldsc_family` passes `hapmap3_bed` to `plink2 --extract range`, which is 1-based inclusive (tested: `range` == `bed1`). A strict 0-based BED would also select POS-1 there, so a `.range.txt` is shipped alongside the standard BED (`--extract bed0`). `munge_sumstats --merge-alleles` and the MR scaffold want rsIDs and alleles (`.snplist`), and the core fixture uses `chr:pos:ref:alt` IDs (`.variant_ids.txt`). All are tiny.
- No MAF filter: consumers apply their own.
- 7 chr22 source records carry merged IDs (`rs9617611,rs12170671`); the first rsID is kept.
- `hm3_no_MHC` is not shipped separately: the panel has no chr6, so it would equal `.snplist`.

**Numbers:** R1 1,586; R2 2,799; R3 2,741; R4 919; R5 1,742; R6 1,605; R7 1,580; chr22 47,553. 53,173 match a `core-1kg-hg38-panel-geno-v1` variant by ID; `--extract range --snps-only` selects 53,224. Byte-identical rebuilds.

## D11 — PRS-CSx LD panels: real panels instructions only; CI uses our own 1000G-built panel (2026-12-02, agent, BUILD_PLAN step 8)

**Decision:** `REF_PRSCSX_LD_PANELS` (the authors' 1KG/UKBB panels) becomes `storage = instructions only`. `datasets/ref-prscsx-ld-panels/` holds `DOWNLOAD.md` + `PROVENANCE.md` and no data. CI uses a new dataset, **`CORE_1KG_HG38_PANEL_PRSCSX_LD`** (`datasets/core-1kg-hg38-panel-prscsx-ld/`, release `core-1kg-hg38-panel-prscsx-ld-v1`). It is an LD reference in the exact PRS-CSx "1kg" layout, computed here from the core 1000G 30x genotypes.

**Options considered:** (a) slice the upstream 1KG panels to the region panel, EUR + AFR, and publish them. (b) Instructions only with a purely synthetic stand-in (random LD with the right headers). (c) Instructions only, plus a stand-in built from open 1000G genotypes in the same format.

**Why (c):**
- The PRScsx repo's MIT licence covers "the Software and associated documentation files". The panels are hosted outside the repo (Dropbox, Broad personal pages) with no stated licence, and the UKBB panels are derived from UK Biobank (approved-access) data. An unclear licence means instructions only (BUILD_PLAN), which rules out (a).
- The upstream panels are also GRCh37 and spread over the whole genome, so a slice would not line up with the GRCh38 region panel without liftover.
- A purely synthetic stand-in (b) gives fake LD. Building from 1000G costs about 20 s and gives real LD that matches the core fixture, its samples and the panel.

**Choices for the stand-in:**
- **SNPs:** HapMap 3.3 hg38 biallelic PASS rsID SNPs in R1–R7 or at chr22 backbone positions, matched to core-fixture variants by chr:pos:ref:alt. Duplicated positions or rsIDs are dropped. Result: 53,164 SNPs (chr1 1,531; chr2 2,702; chr10 2,656; chr19 2,508; chr22 43,767). 22,232 of these rsIDs are in the PRScsx pipeline's container b37/b38 map.
- **Populations:** all 5 superpopulations, not only EUR + AFR. Each population is its own tarball, so CI downloads only what it uses, and the pipeline's existing test descriptor uses AFR/EAS/EUR. Per population, a SNP is included at MAC ≥ 2 of 200 alleles (MAF ≥ 0.01). Otherwise FRQ = FLP = 0, as upstream.
- **Alleles:** mult A1/A2 = ALT/REF and FRQ = ALT frequency. Each population's A1 is its minor allele, and FLP = ±1, so PRS-CSx's flip step gets exercised.
- **LD blocks:** 50–100 consecutive SNPs within each region or backbone stretch, cut at the largest 1000G INFO/CM gap. Shared across populations, 700 blocks in total. With 100–200-SNP blocks the release was 143 MB; 50–100 halves it to 81 MB. We don't use LDetect blocks (hg19, licence not checked).
- **Values and files:** r is computed exactly from integer cross-products, rounded to 6 decimals; it matches plink2 --r-unphased. HDF5 is float64 with gzip, `track_times=False`. The per-population layout is shipped as a deterministic tar + bgzip, because release assets are flat.
- **Coordinates:** BP is GRCh38 (repo convention; upstream is GRCh37). CHR is a bare integer because PRS-CSx parses it with int(); this is a format-required exception to the `chr` prefix rule.
- **New tool:** h5py=3.15.1 (hdf5 1.14.6) added to the env; byte identity depends on the HDF5 version.

**Result:** 81 MB total (afr 21.7, amr 17.4, eas 10.5, eur 13.2, sas 14.0, snpinfo_mult 4.4 MB). Rebuilds are byte-identical, and `--verify` passes.

PRS-CSx (commit bdf5f30) ran with `--pop=EUR,AFR --meta=True` on chr1/19/22 and wrote posterior effects. chr22 takes about 3 min per 200 MCMC iterations, so fast CI should use `--chrom=1,19`.

## D12 — GTEx v8 PredictDB models: MASHR eQTL + sQTL, 3 tissues, whole models inside R1–R7 (2026-12-02, agent, BUILD_PLAN step 9)

**Decision:** `datasets/ref-gtex-predictdb-models/build.sh` builds release `ref-gtex-predictdb-models-v1`. It contains one tarball, `gtex_v8_mashr_panel.tar.gz`, in the upstream layout: `eqtl/mashr/mashr_<T>.{db,txt.gz}`, `sqtl/mashr/mashr_<T>.{db,txt.gz}`, the two S-MultiXcan covariances and the upstream README. T = Whole_Blood, Liver, Adipose_Subcutaneous. A manifest ships alongside. The source is Zenodo 10.5281/zenodo.3518299 (v1, 2019-10-24, **CC BY 4.0**; predictdb.org links to it and gives the same licence). Each file's size and md5 are pinned from the Zenodo record.

**Choices and why:**
- **MASHR only, not elastic net.** The post-GWAS twas_swas module plans MASHR eQTL + sQTL + covariances. The PrediXcan pipeline uses elastic net, but only needs a real-format check, and the elastic-net `.db` schema is the same (weights/extra). Elastic-net covariances are 10 + 8.9 GB, against 0.98 GB for everything MASHR.
- **eQTL and sQTL both,** because twas_swas lists sQTL as required. The cost is small after filtering.
- **3 tissues:** Whole_Blood (the most-used PrediXcan tissue), Liver (lipid anchors: PCSK9, APOB, LDLR, APOE, PNPLA3) and Adipose_Subcutaneous (T2D/TCF7L2, lipids). The inventory asked for 1–3.
- **Gene selection.** Keep a gene or intron only if **all** its weights lie in `regions.bed`, which keeps whole upstream models; partial models would give wrong predictions and wrong `n.snps.in.model`. Options considered: keep any gene with ≥ 1 weight in the panel and truncate it; also use backbone positions. MASHR models are small cis models and nearly all panel genes are fully inside: only 1 Whole_Blood gene was lost. The backbone is not used, because the anchor genes are in R1–R7 and the backbone holds only HapMap3 SNPs.
- **S-MultiXcan covariances:** keep rows for genes kept in any chosen tissue whose two variants are both in R1–R7.
- **Format fidelity:** fresh sqlite db with the upstream CREATE TABLE/INDEX statements, sorted rows, VACUUM. Covariance rows keep the upstream order. Byte-identical rebuilds, and the manifest also carries content hashes of the decompressed covariance files.
- **D1.6 follow-up confirmed with real models:** real MASHR eQTL models (Whole_Blood + Brain_Hypothalamus) have genes in **all 7 regions**: R1 2, R2 11, R3 10, R4 30, R5 57, R6 13, R7 13. The full 49-tissue census is written to the manifest at build time. Whole_Blood: 111 genes / 194 weights in the panel; 192/194 weights match core fixture variants.
- **Download route:** Zenodo returns HTTP 403 ("unusual traffic") to the local build network. `build.sh` fetches only from the official Zenodo URLs with md5 checks, and the dataset is built on a GitHub runner with the `build-dataset` workflow. I tried an Internet Archive copy of the Zenodo URLs as a fallback; the permission system blocked it, so build.sh does not use it.

## D13 — REF_MSIGDB: CC BY 4.0 MSigDB subset, KEGG/BioCarta excluded with synthetic stand-ins (2026-12-02, agent, BUILD_PLAN step 6)

**Decision:** Publish a subset of MSigDB v2026.2.Hs as release `ref-msigdb-v1`. It has Hallmark (all 50 sets) and, from c2.cgp, c2.cp.pid, c2.cp.reactome, c2.cp.wikipathways, c3.mir, c3.tft and c5.go.bp, the top 20 sets with at least 2 R1-R7 protein-coding genes and at most 200 members. Sets keep all their members. Merged c2.all and c3.all files are included. The release has symbols and Entrez GMTs and MAGMA set-annot files. It also has 5 synthetic `NFTK_NULL_*` sets (no signal or anchor genes) and 5 synthetic `BIOCARTA_NFTK_SYNTH_*` stand-ins (`_01` holds the planted signal genes). KEGG_LEGACY, KEGG_MEDICUS, BioCarta and ST_ sets are never downloaded, and `build.sh` fails if any of them appear in the output.

**Options considered:** full MSigDB (~35k sets, too big, includes restricted sets); instructions only (not needed: the licence is CC BY 4.0); a hand-picked handful of sets.

**Why:** The MSigDB licence page says CC BY 4.0 for v6.0-v7.5.1 and v2022.1+, with separate terms for KEGG (Kanehisa copyright; MEDICUS is CC BY-SA) and BioCarta (permission granted to Broad only). The site asks for free registration, but the release files download without an account, and the licence sets the redistribution terms. Attribution ships with the release as `nftk_panel_msigdb.NOTICE.txt`. Synthetic BioCarta sets let the pathway_enrichment config, which lists BIOCARTA, run in CI. Selection is ranked and has no RNG, so it is deterministic.

## D14 — SYN_POSTGWAS_GENE_LISTS: seeded synthetic MAGMA/TWAS/SMR gene results with planted pathway signal (2026-12-02, agent, BUILD_PLAN step 6)

**Decision:** Generate gene-level results over the ref-msigdb gene universe (154 panel protein-coding genes that have a symbol and an Entrez ID). There are 14 signal genes: the panel members of REACTOME_PLASMA_LIPOPROTEIN_ASSEMBLY_REMODELING_AND_CLEARANCE plus the regions.bed anchor genes. Signal genes get |z| from U(4.5, 8); all other genes get N(0,1) truncated to |z| < 3. A gene is nominated when it passes Bonferroni. MAGMA nominates all 14 signal genes, TWAS 9 and SMR 8. The release also has scDRS .gs and z-score files, a pathway overlap table and a truth table. The build fails if nominated genes differ from planted genes, or if any null set overlaps. The ref-msigdb sets are rebuilt inside the build and checked against ref-msigdb's committed SHA256SUMS.

**Options considered:** hand-written lists; real chained outputs (the post-GWAS modules are still scaffolds).

**Why:** The inventory strategy is synthetic. The planted, known answers allow exact assertions in CI. It can be swapped for real chained outputs later.

## D15 — SYN_SAIGE_GROUP_FILES: bcftools csq group files on canonical Ensembl 113 transcripts, labels pLoF/missense/synonymous (2026-12-02, agent, BUILD_PLAN step 6)

**Decision:** Build SAIGE group files from the core genotype variants (core-1kg-hg38-panel-geno-v1) in R1-R7. Consequences come from `bcftools csq -l` on Ensembl 113 GFF3, limited to each protein-coding gene's Ensembl_canonical transcript. Each variant gets the most severe of three classes per gene: pLoF (stop_gained/frameshift/splice donor or acceptor/start_lost), missense (missense/inframe/stop_lost) or synonymous. Region names are unversioned ENSG IDs. The files are 5 per-chromosome group files: 147 genes and 1,355 gene × variant rows. The release also has genes.tsv, variants.tsv and gene_list.txt (anchor genes).

**Options considered:** keep the toy GENE1/rs1 files (the IDs don't match any fixture); run VEP + LOFTEE + predictors (that is SYN_VEP_GROUP_FILES_CHR22's job, and too heavy for a core fixture); split missense into damaging_missense/other_missense with fake scores (would look like real predictions).

**Why:** The group files must match the core genotype IDs and the Ensembl 113 gene IDs in ref-ensembl-gene-coords. All 147 do. bcftools is already in the env and is deterministic. CI configs must set `grouptest_annotation = "pLoF,missense,synonymous,pLoF;missense"`. Smoke-tested with SAIGE 1.3.6, which needs a .bim with numeric chromosome names for step 1.

## D16 — REF_VEP_CACHE: fetch from the nf-core annotation-cache mirror, pinned by MD5, Ensembl stream kept as a check (2026-12-02, agent, BUILD_PLAN step 7)

**Decision:** `datasets/ref-vep-cache/build.sh` gets the Ensembl 113 GRCh38 indexed cache files from the nf-core `annotation-cache` bucket (AWS Open Data, `https://annotation-cache.s3.eu-west-1.amazonaws.com/vep_cache/113_GRCh38/homo_sapiens/113_GRCh38/`). That bucket holds the Ensembl tarball already extracted. It fetches whole bin files plus `info.txt` and `chr_synonyms.txt`, and reads `all_vars.gz` by remote tabix using the downloaded CSI. Every file, and each whole remote `all_vars.gz` (S3 single-part ETag = MD5), is pinned by size and MD5 in `sources.tsv`. `build.sh --from-ensembl` streams Ensembl's own 24 GB tarball instead, checks its BSD `sum` against Ensembl's `CHECKSUMS` (`59827 24329938`), and checks every member against `sources.tsv`.

**Why:** Ensembl's FTP streamed at about 1 MB/s (7 h or more for 24 GB). The mirror route takes about 2 min and about 95 MB. A partial stream of Ensembl's tarball matched the mirror: the chr1 R1 bins had identical MD5s, and `1/all_vars.gz` had the same size in the tar listing.

## D17 — REF_VEP_CACHE: licence check; COSMIC and HGMD-PUBLIC records removed (2026-12-02, agent, BUILD_PLAN step 7)

**Decision:** The cut-down Ensembl VEP cache can be redistributed. Ensembl's disclaimer (https://www.ensembl.org/info/about/legal/disclaimer.html, checked 2026-12-02) says "Ensembl imposes no restrictions on access to, or use of, the data provided" and warns that included third-party data may carry its own terms. Under those terms, `all_vars.gz` drops every `COSMIC_MUTATION` row (70,416) and every `HGMD_MUTATION` row (2,718), and strips `COSMIC::` synonyms. The build fails if any COSMIC/COSV/COSM/HGMD string is left. Kept: Ensembl/GENCODE models, the regulatory build, Ensembl-computed SIFT/PolyPhen, dbSNP, ClinVar and RefSeq (public domain), 1000G and gnomAD v4.1 AFs (open/CC0), and UniProt/PharmGKB/OMIM cross-reference IDs (identifiers only). Consequence: VEP's SOMATIC column is empty with this cache. This resolves the TODO item "VEP cache licence and redistribution terms for a cut-down cache".

## D18 — REF_VEP_CACHE v1 contents and VEP check (2026-12-02, agent, BUILD_PLAN step 7)

**Decision:** `ref-vep-cache-v1` = `ref_vep_cache_113_GRCh38_panel.tar.gz` (95.7 MB) + manifest. Contents: the 22 Ensembl bin files (transcripts + `_reg`) covering R1-R7, unchanged; `all_vars.gz` per panel chromosome restricted to R1-R7 (3,836,032 rows), re-indexed with `tabix -C -s1 -b5 -e5`; `info.txt` and `chr_synonyms.txt` unchanged. There are no bins for the chr22 backbone outside R6/R7, so those variants annotate as intergenic. Chromosome names stay bare inside the cache because that is VEP's format, an allowed exception to the `chr` rule; VEP maps the `chr`-prefixed input itself. Determinism: fixed tar mtime, owner and order, `gzip -n`; a fresh-fetch build and `--verify` matched. VEP check (`build.sh --check`, `ensemblorg/ensembl-vep:release_113.4` pinned by digest, `--offline --everything`, with the panel FASTA from `ref-grch38-fasta` when built so HGVS is on): all 95,005 panel sites of the core fixture annotated; transcripts, consequences, SIFT/PolyPhen, MANE, HGVSc/p, gnomAD AF and CLIN_SIG populated; all 9 key variants get the expected consequence on their MANE transcript. Report: `datasets/ref-vep-cache/vep_check.md`.

## D19 — Instructions-only VEP plugin data: CADD, dbNSFP, SpliceAI (2026-12-02, agent, BUILD_PLAN step 10)

**Decision.** REF_VEP_CADD, REF_VEP_DBNSFP and REF_VEP_SPLICEAI stay `instructions only`. Each folder has DOWNLOAD.md (at most 5 steps), PROVENANCE.md and a `build.sh <downloaded file>` that the user runs on their own copy to cut it to the region panel. Nothing is published, and the folders have no SHA256SUMS because there are no release assets. CI uses synthetic stand-ins (SYN_VEP_PLUGIN_OUTPUTS, in the VEP pipeline repo). Each PROVENANCE.md has a "Format (for the synthetic stand-in)" section with the exact header and file names the stand-in must match.

**Why not redistribute.**
- CADD v1.7: free for non-commercial use only; the files say "All rights reserved".
- dbNSFP academic branch: CC BY-NC-ND 4.0 (no derivatives, so not even a slice), and the download needs registration.
- SpliceAI precomputed scores: academic and not-for-profit use only, and the download needs an Illumina BaseSpace account.

**Choices.**
1. **Panel only.** Slices use regions.bed R1-R7 and not the chr22 HapMap3 backbone, because VEP annotates the panel variants. `--regions BED` overrides the panel and `--sites VCF` restricts to the positions in a VCF such as the core genotype fixture.
2. **Chromosome names.** Output keeps the provider's names (bare `1`, `22`, …) rather than converting to `chr`. The VEP 113 tabix plugins (BaseVepTabixPlugin `_get_source_chr_name`) match either way, and users get files that look like the upstream ones. This is a deliberate exception to "chr-prefixed everywhere" for user-built, never-published files.
3. **CADD `build.sh --remote`.** CADD needs no account, so users can slice the pinned v1.7 score-only files (`whole_genome_SNVs.tsv.gz`, `gnomad.genomes.r4.0.indel.tsv.gz` on krishna.gs.washington.edu) straight from the server with remote tabix. The result is 280 MB + 4.5 MB in about 2-3 minutes. The score-only files are enough because the plugin reads only RawScore/PHRED (the inclAnno files are not needed). Pipeline CI must not use `--remote`: it would depend on an academic server and the licence terms.
4. **CADD content hashes are committed** in `datasets/ref-vep-cadd/CONTENT_SHA256` (sha256 of the decompressed text plus row counts, no data), so users can check their slice with `--verify`.
5. **dbNSFP inputs.** build.sh accepts the provider zip (it streams only the chr1/2/10/19/22 members with `python -I zipfile`, without unzipping) or a VEP-ready tabix file. The output is named `dbNSFP<v>_grch38.panel.gz` because the plugin parses the version from the file name.

**Checks.**
- CADD `--remote` run twice: every output file byte-identical. A third run with `--verify` matched the committed CONTENT_SHA256.
- dbNSFP and SpliceAI build.sh were tested on fabricated files in the provider layouts (zip with gzip members, VEP-ready tsv, SpliceAI VCF, `--sites`). Row counts matched the expected 479, and two runs were byte-identical.
- All three build.sh pass shellcheck.

## D20 — REF_VEP_LOFTEE: data from Ensembl 113, synthetic PhyloCSF, one release (2026-12-02, agent, BUILD_PLAN step 9)

**Decision:** publish one release, `ref-vep-loftee-v1` (75 MB). It holds the GERP bigWig, the ancestral FASTA (+fai/gzi), `loftee.sql` and the LOFTEE plugin tarball, all sliced to R1–R7.

**Sources:**
- GERP and the ancestral sequence come from the **Ensembl 113 FTP**, not LOFTEE's personal-web-space copies. Ensembl data has a clear no-restrictions licence, and release 113 matches the VEP cache.
- The plugin code is `konradjk/loftee` branch `grch38`, commit `a46b502`. Its licence is **Apache-2.0**; the inventory said MIT, which was wrong.

**PhyloCSF is synthetic:**
- The real GRCh38 `loftee.sql.gz` has no stated licence, and the repo's Apache-2.0 covers only the code. So it is treated as non-redistributable.
- The release ships a stand-in with LOFTEE's exact schema. It keeps the real Ensembl 113 coding-exon coordinates (6,530 rows / 888 transcripts / 161 genes) and takes its scores from a seeded hash. About 15% of exons get a negative annotated-frame score, so both the PHYLOCSF_WEAK and PHYLOCSF_UNLIKELY_ORF flags appear.
- PhyloCSF only feeds LOFTEE flags and info fields, never HC/LC or LoF_filter, so tests lose nothing.
- `DOWNLOAD.md` links the real file. `build.sh --real-phylocsf <loftee.sql.gz>` makes a local-only real slice in tmp/.
- Compared with the real file over the same transcripts: the real one has 5,549 rows covering 783 of the 888 transcripts, and 5,381 of 5,535 shared keys have identical coordinates.

**Shapes:**
- **GERP:** the remote 12.6 GB bigWig is read only over R1–R7 by HTTP range requests, so it is never downloaded whole. Contigs keep **bare** names, because LOFTEE looks GERP up by the transcript `seq_region_name`, which is bare with the Ensembl cache. Duplicating the contigs under chr names would double the 62 MB file.
- **Ancestral FASTA:** full-length contigs (so `samtools faidx` coordinates are genomic), set to N outside R1–R7. Each contig appears under both `22` and `chr22`, which costs almost nothing after bgzip. This answers the inventory question: a full-length N-padded file works.
- **Integrity checks:** the ancestral tarball and the GTF are checked against Ensembl's BSD `sum` and a pinned sha256. The GERP slice is pinned by the manifest content hash and SHA256SUMS.

**Checks:**
- **VEP 113:** `check_vep.sh` runs ensembl-vep release_113.4 (pinned by digest) offline with the `ref-vep-cache` panel cache and `ref-grch38-fasta`, on 1,634 core-fixture variants near CDS. Results: 62 LoF rows (HC 51, LC 11); GERP_DIST non-zero 41/46; ANN_ORF and PhyloCSF flags present; ancestral allele found 12,701/12,933, plus one ANC_ALLELE filter. All checks PASS.
- **samtools in the VEP container:** the official VEP image has **no samtools**, so LOFTEE's ancestral check is silently skipped there. The check mounts one in. Pipelines using LOFTEE need samtools in their VEP container.
- **Determinism:** three builds were byte-identical (`--verify` passes).

## D21 — SAIGE extdata fixtures: one copy of each file from pinned public commits (2026-12-02, agent, BUILD_PLAN step 11)
**Decision:** SYN_SAIGE_EXTDATA_GENO and SYN_SAIGE_EXTDATA_PHENO are published as two releases, `syn-saige-extdata-geno-v1` (53 files, 41 MB) and `syn-saige-extdata-pheno-v1` (13 files, 0.6 MB).
- **Sources:** SAIGE `extdata/input` at commit `99f9346` (v1.5.3, GPL-3.0) wherever a file exists there. Otherwise the public `pmbb-nf-toolkit-saige-family` `test_data/` at `b4d4891`, or `pmbb-nf-toolkit-plink-2.0-gwas` at `3fb77ea` for one CSV. Never the LPC and never the private dev repos.
- **Deduplication:** files are matched by git blob hash, so about 303 files (≈275 MB) plus the workbench copies come down to 1 copy each. Each file is listed in `manifest.tsv` with its sha256, and the build fails on any mismatch.
- **Upstream names kept**, so existing prefixes such as `…_2chr.chr` still work.
- **Name clashes:** where one name had 2 contents, the second gets a suffix (`….complete.csv`, `pheno_descriptions_categories.x1_x2.csv`). The exception is the GWAS plink2 test's pgen/psam copy: it holds the same genotypes and differs only in a pgen header flag and a FID column, so it is dropped in favour of the copy the other 4 tests use.
- **Flip fixture:** rebuilt with `make_alt_major_fixture.py` (the inventory recipe) and checked byte-identical to the published copy.
- **The `_22chr` step-1 prefix:** only `_22chr.bim` is published, because upstream's `_22chr.bed`/`.fam` are byte-identical to `poly.bed`/`.fam` (32 MB). Users link the two files.
- **Not published:** files that are broken in the source repo (a truncated `_22chr.bed` and a `.bim` that is really a `.bed`) and files no test reads. Cohort tables stay in `syn-cohort-tables`. The sparse GRM, toy gene-location files and the PheWAS-meta fixture stay in the pipeline repo, as the inventory says.
- **Licence text:** SAIGE's GPL-3.0 text ships as an asset in both releases.

**Options considered:** copy every test folder as is (≈275 MB, many duplicates); regenerate everything with PLINK (bytes would depend on the PLINK version, and the hand-edited CSVs can't be regenerated).
**Why:** pinned public copies, checked by hash, rebuild byte-identically. Deduplication meets the inventory's "~40 MB" target, and keeping upstream names lets pipelines swap paths with no config logic.

## D22 — Sex-specific code lists expanded from the phenotyping YAMLs (2026-12-02, agent, BUILD_PLAN step 11)
**Decision:** REF_SEX_SPECIFIC_CODE_LISTS is published as `ref-sex-specific-code-lists-v1` and marked redistributable.
- **Contents:** the 4 phenotyping `community/sex_specific/*.yaml` files (public repo at `8bbec64`, MIT), unchanged. For each vocabulary, also `sex_specific_<v>.pheno_list.txt` (the format `sex_specific_pheno_file` expects) and a `.codes.tsv`.
- **How the lists are made:** the YAML glob keys are expanded with fnmatch against each vocabulary's full code set, read at build time only.
  - phecodeX: `phecodeX_R_sex.csv` (PhecodeX `6c5c6f7`).
  - phecode 1.2: PheWAS `sex_restriction.RData` (`eae96fa`).
  - ICD-10-CM: the CMS FY2025 order file, header codes included.
  - ICD-9-CM: CMS v32 billable codes plus their 3- and 4-character parents.
- **Pinning:** for the CMS zips, the sha256 is pinned on the file inside each zip, not the zip.
- **Code format:** codes are dotted the way the phenotyping pipeline names its output columns.
- **Checks:** every key matches at least 1 code; no code is both female and male; the phecode counts equal the YAML headers (phecodeX 241/64, phecode 1.2 110/33).

**Options considered:** instructions only, because PhecodeX has no licence; publishing the YAMLs alone (but the SAIGE and Plink2 pipelines need plain lists).
**Why:** the YAMLs are already our own public MIT files. The lists hold only code identifiers and a sex flag: ICD codes are public domain, and the phecode IDs are already in our public YAMLs. No PhecodeX or PheWAS file is copied, which settles the inventory's "unclear" redistribution status. The YAMLs stay the single source of truth, as the recipe asks.

## D23 — Phecode definitions: instructions only, toy stand-in in syn-saige-extdata-pheno (2026-12-02, agent, BUILD_PLAN step 11)
**Decision:** REF_PHECODE_DEFINITIONS gets `storage = instructions only`.
- `datasets/ref-phecode-definitions/` holds `DOWNLOAD.md`, `PROVENANCE.md`, and `build.sh <downloaded file>`. The script turns `phecodeX_R_labels.csv` or PheWAS `pheinfo.rda` into the pipelines' `PHENO,DESCRIPTION,CATEGORY` table, with an optional `--prefix`. `PROVENANCE.md` records the expected output sha256 for the pinned upstream versions.
- The CI stand-in is the existing toy `pheno_descriptions_categories.csv` (same header), published in `syn-saige-extdata-pheno-v1`.

**Options considered:** fetch at run time plus actions/cache (the earlier inventory value); publishing phecode 1.2 from the PheWAS R package (GPL-3).
**Why:** PhecodeX has no licence. phecode 1.2 is GPL-3 inside the R package but comes from phewascatalog, which states no licence. Core CI only needs a table to join on `PHENO`. A GPL-3 phecode 1.2 release is still possible later if extended tests need real labels.

## D24 — Mini LOKI DB for Biofilter 2.4.3: sources, slice rule, reproducibility (2026-12-02, agent, BUILD_PLAN step 9)

**Decision:** `datasets/ref-loki-db/build.sh` builds `loki_panel.db` with Biofilter 2.4.3's own `loki-build.py`, unmodified and offline (`--cache-only --from-archive`). The inputs are NCBI Entrez Gene and dbSNP b151 loader files, cut down to the panel first. It is published as release `ref-loki-db-v1`:
- `loki_panel.db` (22 MB)
- `loki_panel_sources.tar.gz` (7.5 MB, the filtered loader inputs)
- `loki_panel.manifest.tsv`

29 MB in total.

**Choices and why:**
- **Real loki-build.py, not a hand-made SQLite.** The schema, indexes, zones and settings are exactly what Biofilter 2.4.3 expects. The toolkit containers run 2.4.3, and the 4.x Parquet bundle is a different format.
- **Sources: entrez + dbsnp only.** The toolkit only uses Biofilter for position → rsID / gene / upstream / downstream annotation (`BIOFILTER_POSITIONS`). Pathway, GWAS and chain sources are not loaded.
- **dbSNP b151 (GRCh38.p7)** is the last build with the `chr_rpts` format that LOKI 2.4.3 reads. It has been frozen since 2018, and its md5s are pinned. The LOKI default options are kept (`suspect=no`, `unvalidated=yes`, `withdrawn=no`), plus `merges=yes,roles=no`. Roles need the multi-GB `SNPContigLocusId` table and are unused by the toolkit.
- **Gene set = the same rule as D5:** genes with a GRCh38 primary-assembly placement overlapping R1-R7 or the chr22 backbone span (chr22:15,293,368-50,794,690), with real coordinates. All NCBI gene types are kept, as in a full LOKI build: 5,605 genes, 569 of them protein-coding. The previous agent's draft used "every chr22 gene + R1-R5 ±500 kb". It was dropped because it put genes outside the panel.
- **SNPs = dbSNP rows at positions of the shared 1000G panel VCF** (POS, and also POS+1 for indels, because dbSNP reports deletions at the first deleted base): 249,498 loci, 81,736 merges.
- **NCBI Gene changes daily.** A human-only snapshot (Last-Modified 2026-12-01) is cached. The filtered inputs are pinned by content sha256 in the committed `sources.manifest.tsv` and published as `loki_panel_sources.tar.gz`:
  - `build.sh --sources <tar.gz>` gives an exact rebuild with no NCBI downloads;
  - `--refresh` accepts a new snapshot, which must then be published as v2.
  The DB also stores the gzip sizes/md5 of the loader files, so the `--sources` path is the reliable exact rebuild on other machines.
- **Reproducibility:** byte-identical rebuilds (`--verify` passes, with and without `--sources`). What was needed:
  - `PYTHONHASHSEED=0`, because LOKI assigns row IDs while iterating sets of strings. Because of this, loki-build.py runs with `-s -P`, `PYTHON*` path variables unset and an empty cwd, instead of `-I`, which would ignore the seed.
  - Fixed `source.updated` / `source_file.modified` timestamps, then VACUUM.
  - A deterministic tar.gz.
- **Runtime shims (`scripts/run_loki.py`, no source edits)** let 2.4.3 run on the env's Python 3.12 / apsw 3.54:
  - a `wget` stub;
  - `'rU'` mapped to `'r'`;
  - the `'SQLError: '` prefix restored on apsw "no such database" errors;
  - `FileFinder.find_module` re-added.
- **Smoke test in build.sh:** `biofilter.py` annotates 8 key fixture variants with the expected rsID and gene: PCSK9 rs11591147, APOB rs693, TCF7L2 rs7903146, LDLR rs688, APOE rs429358/rs7412, APOL1 rs60910145, PNPLA3 rs738409. APOL1 G1 rs73885319 is flagged "suspect" in dbSNP b151 and LOKI drops it by default (so does the production DB), so the other G1 SNP is used. Biofilter reports a gene only for positions with an rsID.
- **Consumer check:** in python:3.10-slim + Biofilter 2.4.3 (the Plink_2.0_GWAS Dockerfile setup), the DB annotates correctly with apsw 3.39.4 / 3.41.2 / 3.44.2. With the current pip default apsw (3.54), stock Biofilter 2.4.3 crashes on any knowledge DB (`apsw.SQLError: no such database: db`), so the pipeline Dockerfiles need `apsw<3.45`. That is a change in other repos, so it was reported, not made.
- **Licence:** NCBI Gene / dbSNP are public domain. The UniProtKB cross-references (from `gene_refseq_uniprotkb_collab`) are CC BY 4.0 and attributed in PROVENANCE.md. Biofilter (MIT) is only used to build and is not redistributed.

**Result:** 29 MB (inventory guess was < 20 MB; the extra is mostly NCBI "biological-region" genes on chr22 and the shipped source archive), well under the 500 MB asset budget. The build takes about 2 min from cache; the first run downloads about 3.5 GB of dbSNP reports.

## D25 — Pre-public check: build-dataset refuses instructions-only datasets (2026-12-02, agent, BUILD_PLAN step 12)

- **Context:** the pre-public checklist asks to confirm that data we can't redistribute (e.g. the real CADD slice in `datasets/ref-vep-cadd/out/`) never reaches a release asset or a workflow artifact. Today no release or artifact holds it, and `ref-vep-cadd/build.sh` exits without an input file. But `build-dataset` uploads `out/` as an artifact for any dataset that builds, so a later change to such a `build.sh` could leak it.
- **Decision:** `build-dataset` fails at input validation for any dataset folder with `DOWNLOAD.md` and no committed `SHA256SUMS` (ref-vep-cadd, ref-vep-dbnsfp, ref-vep-spliceai, ref-phecode-definitions, ref-prscsx-ld-panels). `ref-vep-loftee` has a `DOWNLOAD.md` for the optional real PhyloCSF data but its default build is the published synthetic one, so it keeps working.
- **Other step 12 results:** scrub check and path/host/user greps clean (tree and history); all 21 releases match their committed `SHA256SUMS` (asset file, names and GitHub sha256 digests); every PROVENANCE.md reviewed, two redistribution statements added. The `usage.csv` repo names, commit-author emails in the history and making the repo public are left to Zach (stop conditions).

## D26 — Repo names in the inventory are the public pipeline repos (2026-12-02, Zach)

- **Decision:** `usage.csv` `repo` (and every other mention in the inventory, TODO and docs) names the public repo each pipeline is or will become, `pmbb-nf-toolkit-<x>` (overhaul plan P1), not the development or project repo the rows were collected from.
- **Post-GWAS:** each module is its own pipeline, and its `pipeline` value is the module name: `sumstats_munging`, `locus_definition`, `ldsc`, `finemapping`, `gene_enrichment`, `pathway_enrichment`, `single_cell_enrichment`, `genetic_correlation`, `mendelian_randomization`, `smr`, `twas`, `post_gwas_report`, in `pmbb-nf-toolkit-<module with hyphens>`. PrediXcan is `pmbb-nf-toolkit-predixcan`; the SAIGE pipelines are `pmbb-nf-toolkit-saige-family`; phenotyping is `pmbb-nf-toolkit-phenotyping`; the legacy pipelines keep their existing public names (`plink-2.0-gwas`, `gwama-meta-analysis`, `exwas-meta-analysis`, `prs-csx`, `plink2-score`, `plink-clump`, `vep`).
- **Why:** unpublished project and development repo names shouldn't appear in a public repo, and the labels should still say which pipeline uses each dataset after the overhaul. The mapping is the `REPO` dict in `inventory/src/usage_rows.py`. Repo names for the post-GWAS modules are provisional until those repos are created; rename them there if they change.
- **2026-12-10 (Zach): PLINK pipelines renamed.** `pmbb-nf-toolkit-plink-2.0-gwas` → `pmbb-nf-toolkit-plink2-gwas` and `pmbb-nf-toolkit-plink-clump` → `pmbb-nf-toolkit-plink2-clump` (PLINK pipelines are `plink2-<what>`, with the PLINK version stated in the pipeline, not the name). `REPO` and `usage.csv` use the new names; the `pipeline` labels (`Plink_2.0_GWAS`, `Plink_Clump`) and the dataset builds that pin files in the legacy public repos at fixed commits keep the old names.

## D27 — Git author identity (2026-12-02, Zach + Claude)

- **Decision:** commits in this repo are authored as `frogriguez <10550104+frogriguez@users.noreply.github.com>` (repo-local `git config`), so no personal email is published.
- **Earlier commits:** the 28 commits before this change carry a personal email. Changing them means rewriting history (`git filter-repo --mailmap`), force-pushing `main`, and re-pointing the 21 release tags to the rewritten commits. Release assets don't change. This breaks the repo's "no force push / history rewrite" and "never edit a published release" rules, so it is done only if Zach says so, once, before the repo goes public.
- **Done (2026-12-02, Zach's call):** `git filter-repo --mailmap` mapped the personal email to the noreply address in all 29 commits. `main` and the 21 tags were force-pushed; every rewritten tag commit has the same tree as before. All 21 releases kept their IDs, assets, sizes and digests (compared before/after via the API). A mirror backup of the old history was kept locally until the swap was verified. This is the only history rewrite; the no-rewrite rule applies again from here.

## D28 — Keep the inventory CSVs in sync automatically (2026-12-03, Zach + Claude)

- **Decision:** a local pre-commit hook (`.pre-commit-config.yaml`, `inventory-build`) runs `python3 inventory/src/build.py` whenever a file under `inventory/` is staged; if the CSVs change, the commit stops so the regenerated CSVs get staged. The `inventory` GitHub workflow runs the same build on push/PR touching `inventory/**` and fails if `git diff` shows the CSVs differ.
- **Why:** nothing enforced the rebuild, so a `*_rows.py` edit could land without its CSVs. A bot that commits regenerated CSVs to `main` was rejected: it adds commits nobody wrote and races with pushes; the check-and-fail pair gives the same guarantee.

## D29 — Supporting tools GRS and GWAS_Catalog_Lookup get inventory rows (2026-12-03, Zach + Claude)

- **Decision:** the overhaul plan now migrates `GRS` and `GWAS_Catalog_Lookup` in a new Phase 3b (supporting tools for PLINK2 Score and the post-GWAS pipelines), so `usage.csv` lists them. Repo names `pmbb-nf-toolkit-grs` and `pmbb-nf-toolkit-gwas-catalog-lookup` are provisional: Phase 3b decides whether each becomes a pipeline or a module folded into a consumer.
- **Rows:** GRS reads sumstats + a SNP list (`CORE_SIM_SUMSTATS_PANEL`). The catalog lookup reads `REF_GWAS_CATALOG` and clump output on the same fixture. Its legacy `trait_map` (an EFO map from a study phenotype dictionary) and Open Targets inputs have no dataset yet; scope them in Phase 3b.
- **2026-12-10 (Zach): GRS is not a standalone pipeline.** It becomes an optional "build weights from sumstats + SNP list" step in PLINK2 Score (overhaul P30, Phase 3b T1). Its two `usage.csv` rows now belong to `Plink2_Score` (process `build_weights_from_sumstats`, param names provisional until the feature PR), and the `pmbb-nf-toolkit-grs` repo name is gone. `GWAS_Catalog_Lookup` is unchanged.

## D30 — Repo names in git history can stay public (2026-12-03, Zach)

- **Context:** D26 removed unpublished project and development repo names from the tree, but commits made before it still mention `achilles-tendinopathy-post-gwas`, `predixcan-pmbbv4`, `geno_pheno_workbench`, `pmbb-nf-toolkit-phenotyping-dev` and `pmbb-nf-toolkit-saige-family-dev` (6–8 commits each). They become visible when the repo goes public.
- **Decision:** the names are fine to be public. No history rewrite; D27 stays the only one.
- **Pre-public re-check (2026-12-03):** scrub check passes on the tree; commits since step 12 add no paths, hosts or PMBB data; no release note mentions the LPC or private repos; no repo secrets; `build-dataset` is `workflow_dispatch` only and `inventory` is read-only. Zach makes the repo public through the web UI. After that: rulesets protecting `main` and all tags (no deletion, force push or tag update; creation allowed so `build-dataset` can publish `-vN`).

## D31 — Public VEP test input from 1000G + ClinVar, as a shared release (2026-12-09, Claude)

- **Context:** the legacy VEP test VCFs are PMBB variant sites. Zach OK'd publishing them (2026-12-01/02), but they don't chain with the core fixtures, and the overhaul plan first sketched a PMBB-exome-based rebuild on the LPC. A public 1000G build replaces both (2026-12-09).
- **Decision:** `syn-vep-input` (SYN_VEP_INPUT_VCF): 4,527 sites-only records in R1-R7 only (the VEP cache and FASTA slices cover only those regions), a seeded per-region sample of the shared 1000G 30x subset enriched for coding variants plus ClinVar 20261122 P/LP records, one VCF per chromosome in the legacy `chromosome_<N>.info.vcf.gz` layout with `chunks_file` and `batches_file`. Published as a shared release asset (`syn-vep-input-v1`), not in the VEP repo: `syn-vep-plugin-outputs` and the planned VEP-made SAIGE group files chain on it.
- **Checked:** byte-identical rebuild; VEP 113 `--everything` annotates all 4,527 records with no REF mismatch (`datasets/syn-vep-input/vep_check.md`).

## D32 — Fabricated-score stand-ins for CADD, dbNSFP and SpliceAI (2026-12-09, Claude)

- **Context:** CADD, dbNSFP (incl. REVEL) and SpliceAI can't be redistributed (D19), but the VEP pipeline's group files depend on their scores.
- **Decision:** `syn-vep-plugin-outputs` (SYN_VEP_PLUGIN_OUTPUTS): files with the real names, layouts and indexes, covering exactly the `syn-vep-input-v1` alleles, with scores that are a deterministic function of a seed, the allele and the field name, scaled by consequence class (from `bcftools csq` on Ensembl 113) so the legacy group-file thresholds (CADD PHRED ≥ 28.1, REVEL ≥ 0.773, SpliceAI DS ≥ 0.2) have hits. Ships `NOTICE.txt` saying every score is fabricated. Mock VEP tab outputs for unit tests are left to the VEP repo.
- **Checked:** byte-identical rebuild; VEP 113 with the real CADD, dbNSFP and SpliceAI plugins reads all three (`datasets/syn-vep-plugin-outputs/vep_check.md`).
