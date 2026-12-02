# Provenance: `core-sim-sumstats-panel` (CORE_SIM_SUMSTATS_PANEL, was CORE_SIM_SUMSTATS_CHR22)

Simulated GWAS summary statistics for **4 traits × 3 ancestries (EUR, AFR, EAS)** on the region panel (R1–R7 + chr22 HapMap3 backbone), GRCh38. The z-scores are simulated from the LD of the core genotype fixture (inventory recipe **option B**), with **known h2, rg, planted causal variants and a known causal (MR) effect**. Files follow the toolkit I/O standard v0 for sumstats (GWAS-SSF column names). BUILD_PLAN step 5; the decision entry is "Simulated sumstats" in `docs/DECISIONS.md`.

Release: `core-sim-sumstats-panel-v1`. Rebuild: `conda activate nftk-test-data && datasets/core-sim-sumstats-panel/build.sh` (about 15 s with inputs cached). `build.sh --verify` rebuilds into a temp dir and diffs against the committed `SHA256SUMS`. The sibling dataset `syn-gwas-sumstats-hm3` uses the same engine, seed and true effects.

Nothing here is real association data: every number is simulated. Only public 1000 Genomes genotypes (for LD) and public HapMap3 rsIDs are used. Nothing is derived from PMBB.

## Files (prefix `core_sim_sumstats_panel`)

| File | What |
|---|---|
| `.{EUR,AFR,EAS}.{qt1,qt2,bt1,bt2}.tsv.gz` | 12 sumstats files (bgzip, tab-separated, one header row). Columns: `chromosome base_pair_location effect_allele other_allele beta standard_error effect_allele_frequency p_value variant_id n rsid`, plus `n_cases n_controls` for `bt*`. |
| `.manifest.tsv` | One row per sumstats file: `file cohort ld_ancestry trait pheno trait_type n n_cases n_controls n_variants n_p_lt_5e8 min_p`. Also committed as `manifest.tsv`. |
| `.truth_params.tsv` | Global simulation parameters (seed, causal count, correlations, MR effect, block and z model). |
| `.truth_traits.tsv` | Per ancestry × trait: target polygenic h2 (EUR), realized polygenic and total h2, liability-scale h2 for binary traits, case fraction, prevalence, number of causal variants. |
| `.truth_rg.tsv` | Realized genetic correlation for every trait pair in each ancestry, and the realized cross-ancestry correlation of standardized polygenic effects per trait (Popcorn truth). |
| `.truth_planted.tsv` | The 7 planted variants: trait, ID, rsID, gene, per-allele beta, and per ancestry the EAF, variance explained and whether the variant is in that ancestry's sumstats. |
| `.truth_effects.tsv.gz` | Every causal variant (1,007 rows): per-allele effect of the ALT allele for each trait × ancestry (`NA` = not in that ancestry's sumstats). Use it to score fine-mapping and PRS. |
| `SHA256SUMS` | Checksums of every asset above. |

### Column conventions

- `chromosome` has **no `chr` prefix** (`1`, `2`, `10`, `19`, `22`), as the I/O standard v0 (`pmbb-geno-pheno-toolkit/standards/v0/sumstats.md`) requires. `variant_id` is the core fixture ID **`chr<N>:<POS>:<REF>:<ALT>`** (e.g. `chr19:44908684:T:C`), so it joins directly to the `.bim`/`.pvar` of `core-1kg-hg38-panel-geno` and its per-superpopulation LD reference.
- `effect_allele` = ALT, `other_allele` = REF. `beta` and `effect_allele_frequency` refer to ALT. `beta` is per allele in trait-SD units (quantitative) or log-OR (binary).
- `effect_allele_frequency` = ALT frequency in that ancestry's 100 fixture samples (multiples of 0.005).
- `rsid` = the HapMap 3.3 rsID when the variant is a HapMap3 SNP (allele match in either orientation), plus the curated rsIDs of the planted variants and APOL1 G1 rs60910145; otherwise `NA`. 44,515 of 78,948 EUR rows have an rsID.
- `n` is constant per file. Binary traits: `n_cases`/`n_controls` from the case fraction.
- Missing values: `NA`. Rows are in genomic order (chr1, chr2, chr10, chr19, chr22). Split multiallelic sites appear as separate rows with distinct `variant_id`s.

## Contents (v1)

| Cohort | LD samples | N | Variants (MAF ≥ 0.01 in the ancestry) |
|---|---|---|---|
| EUR | 100 EUR | 50,000 | 78,948 |
| AFR | 100 AFR | 20,000 | 109,616 |
| EAS | 100 EAS | 30,000 | 69,463 |

| Trait | Type | Model | Planted variants (per-allele beta of ALT) |
|---|---|---|---|
| `qt1` | quantitative | polygenic h2 0.02 (EUR) + planted | APOE rs7412 `chr19:44908822:C:T` (−0.298; 1.0% of variance in EUR), APOE rs429358 `chr19:44908684:T:C` (+0.195; 0.8% in EUR), PCSK9 R46L `chr1:55039974:G:T` (−0.5; EUR only, EAF 0.01) |
| `qt2` | quantitative | polygenic h2 0.02, polygenic rg 0.5 with qt1, + planted | PNPLA3 rs738409 `chr22:43928847:C:G` (+0.169; 1.0% in EUR) |
| `bt1` | binary, case fraction 0.2, prevalence 0.1 | **0.3 × every qt1 effect (causal effect of qt1 on bt1, MR truth)** + own polygenic h2 0.015 + planted | TCF7L2 rs7903146 `chr10:112998590:C:T` (+0.106; 0.5% in EUR) |
| `bt2` | binary, case fraction 0.3, prevalence 0.05 | own polygenic h2 0.015 (rg 0 with the others) + planted | APOL1 G1 `chr22:36265860:A:G` and G2 deletion `chr22:36265995:AATAATT:A` (0.75% each in AFR; **AFR-specific**: absent from EUR/EAS sumstats) |

Realized values in v1 (from `.truth_traits.tsv` / `.truth_rg.tsv`; h2 on the observed scale of the sample):

- Total h2, EUR / AFR / EAS: qt1 0.046 / 0.072 / 0.032; qt2 0.031 / 0.040 / 0.028; bt1 0.026 / 0.036 / 0.016; bt2 0.015 / 0.035 / 0.009.
- rg in EUR: qt1–qt2 0.37 (polygenic target 0.5, diluted by the trait-specific planted variants), qt1–bt1 0.45 (from the causal effect), the bt2 pairs about 0.
- Cross-ancestry correlation of standardized polygenic effects: 0.70–0.76 (target 0.8 on the per-allele scale).
- Genome-wide significant rows (p < 5e-8) per file: 0 (EAS bt2) to 505 (EUR bt1); strongest signal EUR qt1 at APOE rs7412 (p ≈ 1e-110). Mean χ² 1.4–2.2 in EUR.
- Size: 21.0 MB for all assets (12 sumstats files 1.2–2.2 MB each).

LDSC and Popcorn on 5 chromosomes with 100-sample LD give noisy estimates: test that the estimates are in a plausible range and have the right sign (qt1–qt2 and qt1–bt1 positive, bt2 pairs near 0), not that they equal the truth.

## Simulation model (`scripts/simulate_sumstats.py`)

1. **Genotypes and LD.** The core fixture `.bed/.bim/.fam` (500 samples). For each ancestry, its 100 samples (`samples.tsv` superpopulation) and the variants with MAF ≥ 0.01 among them (≥ 2 copies of 200). LD blocks: each region R1–R7 (as in `regions.bed`; R2, R3, R5 are 2 Mb) and the chr22 backbone in 1 Mb bins. LD between blocks is ignored.
2. **Polygenic effects.** 1,000 causal variants drawn uniformly (seeded) from the variants that pass the MAF filter in at least one ancestry, excluding the planted ones. Standardized effects are drawn from a multivariate normal over 4 traits × 3 ancestries with covariance `C_trait ⊗ C_anc` (`C_trait`: qt1–qt2 0.5, other pairs 0; `C_anc`: 0.8 off-diagonal), converted to per-allele effects with the pooled EUR+AFR+EAS frequency, then scaled per trait so the polygenic h2 in EUR equals the target. A causal variant contributes in an ancestry only if it passes that ancestry's MAF filter.
3. **Planted effects.** Fixed per-allele effects, the same in every ancestry, set to explain the stated variance in the reference ancestry (or given directly for PCSK9 R46L). `bt1` adds 0.3 × the full qt1 effect vector (planted + polygenic).
4. **z-scores.** Per ancestry and block, `z = sqrt(N) · (R ∘ T) s + e`, with `R` the block LD in the ancestry's 100 samples, `s` the standardized effects, `T = exp(−(d / 250 kb)²)` a distance taper on the signal term only, and noise `e = Xsᵀ g / sqrt(n)`, `g ~ N(0, I₁₀₀)`, which has covariance exactly `R`. The taper keeps chance long-range correlations of a 100-sample LD matrix from spreading a planted signal across a whole 2 Mb block, while the noise stays consistent with the LD reference that pipelines use (clumping, SuSiE/MESuSiE, LDSC).
5. **Effect sizes.** `se = 1 / sqrt(2pq · N)` (quantitative) or `1 / sqrt(2pq · N · P(1−P))` (binary, log-OR, P = case fraction); `beta = z · se`; `p = erfc(|z| / √2)`.
6. **Liability-scale h2** for binary traits uses the Lee et al. (2011) conversion with prevalence K and case fraction P.

Seeds: every random draw uses `numpy.random.default_rng` seeded from `sha256("nftk-sumstats-v1:<label>")` (labels `effects`, `noise:<cohort>:<trait>`), so a cohort's noise doesn't depend on which other cohorts are simulated. BLAS threads are pinned to 1.

## Sources

| Source | URL | Version | Licence | Used for |
|---|---|---|---|---|
| Core genotype fixture (1000 Genomes 30x, 500 samples) | release `core-1kg-hg38-panel-geno-v1` of this repo (`core_1kg_hg38_panel.{bed,bim,fam}`); the local `../core-1kg-hg38-panel-geno/out/` is used when its checksums match the committed `SHA256SUMS`, else the release is downloaded with `gh`, else the fixture is rebuilt with its `build.sh` | v1 | IGSR open access (see that dataset's PROVENANCE) | LD, allele frequencies |
| Sample list | `datasets/_common/samples.tsv` | `nftk-panel-v1` | IGSR open | ancestry of each sample |
| HapMap 3.3 hg38 (Broad GATK bundle) | `https://storage.googleapis.com/gcp-public-data--broad-references/hg38/v0/hapmap_3.3.hg38.vcf.gz` (remote tabix: R1–R5 + chr22; cached in `datasets/_common/cache/core-sim-sumstats-panel/`) | file dated 2019-12-06 | HapMap: public, no restrictions | `rsid` column |

**Why redistribution is allowed:** the summary statistics are our own simulation (repo licence). The only external inputs are open 1000 Genomes genotypes (used for LD and frequencies; no genotypes are shipped here) and public HapMap rsIDs.

## Steps (`build.sh`)

1. `scripts/common.sh: ensure_sim_inputs`: get the core fixture `bed/bim/fam` (checksum-checked), `samples.tsv`, and the HapMap 3.3 biallelic PASS SNPs in the panel (`chr:pos:ref:alt → rsID`).
2. `scripts/simulate_sumstats.py --mode core`: checks sample order and IDs, checks that every variant is inside `regions.bed` or on the chr22 backbone, simulates, writes the TSVs.
3. `bgzip` the sumstats and `truth_effects`, then `SHA256SUMS` (sorted relative paths, as in `.github/workflows/build-dataset.yml`).

**Determinism:** byte-identical rebuilds (checked 2026-12-02 with `--verify`; numpy 2.5.5, pandas 3.1.2, htslib 1.25). Floats are written with 6 (beta, SE) or 4 (EAF, p) significant digits, so tiny BLAS differences on another machine are unlikely to change the bytes; if they do, the change is in the last digit only.

## Not included (and why)

- **Real GWAS Catalog / Open Targets studies.** Not needed: the MR and catalog-lookup tests are better served by a known causal effect (qt1 → bt1) and planted variants at famous loci with their real rsIDs. Catalog lookups use `REF_GWAS_CATALOG` (step 6). A real CC0 study can be added in a `-v2` if a pipeline needs one.
- Variants with MAF < 0.01 in an ancestry (a GWAS of this kind would filter them; frequency from 100 samples is meaningless below that). PCSK9 Y142X is not in the core fixture at all.
- AMR and SAS cohorts (the consuming pipelines use EUR, AFR and EAS; the engine supports them by adding to `ANCESTRIES`).
- chrX.
