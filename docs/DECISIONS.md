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
