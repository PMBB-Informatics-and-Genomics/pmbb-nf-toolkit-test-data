# Provenance: `syn-gwas-sumstats-hm3` (SYN_GWAS_SUMSTATS_HM3)

Simulated GWAS summary statistics on the **HapMap3 SNPs of the region panel** (R1–R7 + chr22 backbone), GRCh38, in the **legacy geno_pheno_workbench layout** that the GWAMA_META and PRScsx test configs read: `{COHORT}.{bin,quant}_PHENO{1,2}.sumstats.sim.txt.gz` for cohorts AFR, EAS, EUR (PRScsx) and POP1, POP2, POP3 (GWAMA). It replaces the old `Test_Data/simulate_gwas_sumstats.py` output (random statistics on 1,000 random HapMap3 SNPs on each of chr21/22, read from a cluster path). BUILD_PLAN step 5; decision entry "Simulated sumstats" in `docs/DECISIONS.md`.

Release: `syn-gwas-sumstats-hm3-v1`. Rebuild: `conda activate nftk-test-data && datasets/syn-gwas-sumstats-hm3/build.sh` (about 15 s with inputs cached); `build.sh --verify` diffs a fresh build against `SHA256SUMS`.

**Same simulation as `core-sim-sumstats-panel`** (engine `datasets/core-sim-sumstats-panel/scripts/simulate_sumstats.py`, same seed, same true effects; the model, parameters and sources are described in `datasets/core-sim-sumstats-panel/PROVENANCE.md`). The AFR, EAS and EUR files here are exactly the core files restricted to HapMap3 SNPs (same z-scores). POP1, POP2 and POP3 are three more cohorts with independent noise, simulated with EUR, AFR and EAS LD respectively, so a GWAMA meta of POP1–3 is a multi-ancestry meta-analysis with known truth. The truth tables are shipped here too (identical to the core ones).

Nothing here is real association data. Nothing is derived from PMBB.

## Files

| File | What |
|---|---|
| `{COHORT}.quant_PHENO{1,2}.sumstats.sim.txt.gz` | Quantitative traits. Columns: `RSID ID_CHR:POS ID_CHR:POS:REF:ALT #CHROM BP A1 A2 BETA SE P A1_FREQ N`. |
| `{COHORT}.bin_PHENO{1,2}.sumstats.sim.txt.gz` | Binary traits. Columns: `RSID ID_CHR:POS ID_CHR:POS:REF:ALT #CHROM BP A1 A2 BETA OR SE P A1_FREQ N N_CASES N_CONTROLS` (`OR = exp(BETA)`, `SE` is the SE of `BETA` = log-OR). |
| `syn_gwas_sumstats_hm3.manifest.tsv` | One row per file: `file cohort ld_ancestry trait pheno trait_type n n_cases n_controls n_variants n_p_lt_5e8 min_p`. Also committed as `manifest.tsv`. |
| `syn_gwas_sumstats_hm3.truth_{params,traits,rg,planted}.tsv`, `.truth_effects.tsv.gz` | Simulation truth; see the core dataset's PROVENANCE. |
| `SHA256SUMS` | Checksums of every asset above. |

Phenotype names map to the core traits: `quant_PHENO1` = qt1, `quant_PHENO2` = qt2, `bin_PHENO1` = bt1, `bin_PHENO2` = bt2.

### Column conventions

- `A1` = effect allele = ALT, `A2` = REF; `A1_FREQ` = ALT frequency in the cohort's 100 LD samples.
- `RSID` = HapMap 3.3 rsID (every row has one). `ID_CHR:POS:REF:ALT` = core fixture ID (`chr22:15335707:G:A`).
- **`#CHROM` is `chr`-prefixed** (`chr1`, `chr22`), per this repo's convention. The old files used bare numbers. Both consumers already strip the prefix: PRScsx (`make_pgs_input_and_bim`: `str.replace('chr', '')`) and GWAMA_META (`add_chr_pos_to_meta_sumstats`).
- Chromosomes are 1, 2, 10, 19, 22 (not 21/22 as before): PRScsx configs need `chromosome_list = [1, 2, 10, 19, 22]` (or `[22]`), and the LD panels must cover the same chromosomes (`REF_PRSCSX_LD_PANELS`, step 8).

## Contents (v1)

| Cohort | LD ancestry | N (quant; bin) | Cases (bin_PHENO1 / bin_PHENO2) | HapMap3 SNPs (MAF ≥ 0.01 in the ancestry) |
|---|---|---|---|---|
| EUR | EUR | 50,000 | 10,000 / 15,000 | 44,515 (chr1 1,172; chr2 2,118; chr10 2,141; chr19 1,971; chr22 37,113) |
| AFR | AFR | 20,000 | 4,000 / 6,000 | 49,574 |
| EAS | EAS | 30,000 | 6,000 / 9,000 | 40,410 |
| POP1 | EUR | 30,000 | 6,000 / 9,000 | 44,515 |
| POP2 | AFR | 15,000 | 3,000 / 4,500 | 49,574 |
| POP3 | EAS | 20,000 | 4,000 / 6,000 | 40,410 |

Planted signals that are HapMap3 SNPs show up here (APOE rs7412 and rs429358, PCSK9 R46L in EUR, PNPLA3 rs738409, TCF7L2 rs7903146); the APOL1 G1/G2 variants are not HapMap3 SNPs, so `bin_PHENO2` has only polygenic and tag-SNP signal in AFR. Genome-wide significant rows per file: 0–205. Size: 28.4 MB for all assets (24 sumstats files 0.97–1.44 MB each).

## Sources

As for `core-sim-sumstats-panel`: the core genotype fixture (release `core-1kg-hg38-panel-geno-v1`, for LD and frequencies), `datasets/_common/samples.tsv`, and HapMap 3.3 hg38 (`https://storage.googleapis.com/gcp-public-data--broad-references/hg38/v0/hapmap_3.3.hg38.vcf.gz`, remote tabix, public) for the SNP set and rsIDs. HapMap3 membership = a biallelic PASS HapMap 3.3 SNP with the same chr:pos and the same two alleles (either orientation).

**Why redistribution is allowed:** simulated statistics (repo licence) on public HapMap3 SNP IDs; no genotypes are shipped.

## Steps (`build.sh`)

1. `../core-sim-sumstats-panel/scripts/common.sh: ensure_sim_inputs` (core fixture checked against its committed `SHA256SUMS`; HapMap slice cached in `datasets/_common/cache/core-sim-sumstats-panel/`).
2. `simulate_sumstats.py --mode hm3`: same effects as `--mode core`; cohorts AFR, EAS, EUR, POP1, POP2, POP3; rows restricted to HapMap3 SNPs.
3. `bgzip`, `SHA256SUMS`.

**Determinism:** byte-identical rebuilds (checked 2026-12-02 with `--verify`; numpy 2.5.5, pandas 3.1.2, htslib 1.25).
