# Build plan: shared test datasets

**For:** an agent working in this repo with as little human input as possible. Start a session here and say "execute docs/BUILD_PLAN.md".
**Owner:** Zach Rodriguez. **Written:** 2026-12-02. **Overhaul context:** Phase 2, P22 / §7a (every pipeline runs its main path on public data in GitHub Actions).

## Goal

Build every inventory row with `storage = shared test-data repo release asset`, and write the `DOWNLOAD.md` folders for rows with `storage = instructions only`. Each dataset can be rebuilt with `build.sh`, is documented in `PROVENANCE.md`, is published as a release `<name>-v1` with `SHA256SUMS`, and has its inventory row updated. When all are done, the repo is ready to go public (Zach flips it).

## How you work: decide, record, continue

You make the decisions. Don't stop to ask unless a stop condition below applies.

- When a choice comes up (coordinates, sample counts, thresholds, file layout, tool versions, which upstream release), pick the option that best meets the criteria in this file. Write it down in `docs/DECISIONS.md` (one entry: decision, options considered, why, date) and keep going.
- If a recipe in `inventory/` turns out to be wrong or impossible, change the recipe, update the inventory row, and record a decision.
- If a dataset can't be built as planned, use the next rung of the strategy ladder (`inventory/README.md`): synthetic → public subset → toy-built-from-public → public full → fetch-on-the-fly. Record it.
- Licence unclear or "no redistribution" → `storage = instructions only` with a synthetic stand-in. Record it. Never publish it.
- Commit after each dataset (conventional commits). Push to `main` is allowed while the repo is private. Open a PR only if you want a second look at something big.

### Stop conditions (ask Zach, then wait)

1. Making the repo public.
2. Anything derived from PMBB data or LPC paths, however indirect.
3. Spending money: larger or paid runners, paid APIs, any service that needs a card.
4. Editing or deleting a release that's already published (publish `-v<N+1>` instead; that needs no permission).
5. Changes in any other repo. Note needed follow-ups in `TODO.md` instead.

## Decision D1: the region panel (replaces "one chr22 window")

Decided 2026-12-02 by Zach and Claude. Instead of one chr22 window, the core genotype fixture covers a **panel of well-known regions**, plus a **thin chr22 backbone** for tools that need many spread-out SNPs.

Regions are whole **1 Mb VEP cache bins** (`<start>-<end>` where the start is `N*1e6 + 1`). That way the VEP cache slice is just a set of cache files, with no cutting inside a bin. Coordinates are GRCh38. Gene positions below are approximate; **check them against Ensembl 113** before building and record the exact values.

| ID | Region (GRCh38) | Anchor gene(s) | What it tests |
|---|---|---|---|
| R1 | chr1:55,000,001-56,000,000 | PCSK9 | Rare LoF with an ancestry pattern (Y142X, C679X are AFR), low-frequency missense (R46L), lipid signal |
| R2 | chr2:20,000,001-22,000,000 | APOB | Large gene, many missense, rare + common, ClinVar P/LP (FH) |
| R3 | chr10:112,000,001-114,000,000 | TCF7L2 | Strong **non-coding** common signal (rs7903146, T2D); large intronic gene |
| R4 | chr19:11,000,001-12,000,000 | LDLR | Dense ClinVar P/LP, rare variants, gene burden, splice variants |
| R5 | chr19:44,000,001-46,000,000 | APOE / TOMM40 / APOC1 | Very strong common signal; a 2-SNP haplotype (ε2/ε3/ε4 from rs429358 + rs7412); gene-dense region with high LD |
| R6 | chr22:36,000,001-37,000,000 | APOL1 / MYH9 | **Ancestry-specific** variants (G1 = 2 missense, G2 = 6 bp **deletion**, common in AFR, near-absent elsewhere) |
| R7 | chr22:43,000,001-44,000,000 | PNPLA3 / SAMM50 | Common large-effect missense (rs738409, I148M) |
| BB | chr22, HapMap3 SNPs only | (backbone) | Enough spread-out SNPs for LDSC (structure only), GRM, PCs, clumping |

Together these give, at minimum: common and rare SNVs, indels, multiallelic sites, LoF, missense, splice, synonymous, non-coding, ClinVar P/LP, ancestry-differentiated variants, a gene-dense and a gene-sparse region, high and low LD.

**What you may change (record each in DECISIONS.md):**
- Widen a region by one bin, or drop/replace one, if a check below fails or the size budget needs it, as long as every case in the "What it tests" column is still covered somewhere.
- Add a 1 Mb **chrX non-PAR** region if `inventory/usage.csv` shows a pipeline that handles chrX/sex chromosomes in its main path (pick a bin with a well-known gene and several common SNPs). Record either way.

**Checks before building (record the numbers in DECISIONS.md):**
- Each region has ≥ 1 protein-coding gene with ≥ 5 ClinVar P/LP variants, or a GWAS Catalog association with p < 5e-8, in the panel as a whole for each case listed.
- Panel total: ≥ 20 protein-coding genes (Ensembl 113), ≥ 50 ClinVar P/LP sites, ≥ 5 GWAS Catalog genome-wide-significant lead SNPs, ≥ 1 multiallelic site, ≥ 50 indels in the 1000G subset.
- Backbone: ≥ 10,000 HapMap3 SNPs on chr22.
- At least one GTEx v8 PredictDB (MASHR) model gene in ≥ 3 regions (PrediXcan).
- Size budget: the core genotype fixture in all formats ≤ 100 MB; any single release asset ≤ 500 MB; every `core` dataset fits a standard runner (≈ 14 GB disk, 6 h).

## Shared conventions

- **Samples:** 1000 Genomes 30x high-coverage GRCh38 (NYGC, phased, open). Pick **500 unrelated samples: 100 per superpopulation** (AFR, AMR, EAS, EUR, SAS), with a fixed seed. Write the list to `datasets/_common/samples.tsv` (sample, population, superpopulation, sex) and use it everywhere.
- **Panel definition:** `datasets/_common/regions.bed` (R1–R7) plus `datasets/_common/backbone_chr22_hm3.bed`, built once from HapMap3 b38. Every dataset slices with these files, so everything overlaps and pipelines chain.
- **Pinned versions:** Ensembl **113** (VEP cache, GTF, FASTA, to match VEP), ClinVar (record the release date), GWAS Catalog (record the release date), GTEx v8 PredictDB MASHR.
- **Chromosome names:** `chr`-prefixed everywhere (`chr22`), matching GRCh38 UCSC naming. Note any upstream file that uses bare numbers and convert it.
- **Determinism:** fixed seeds; `bgzip` (not `gzip`) for `.gz`; sort outputs; no timestamps in outputs. If a tool can't produce byte-identical output, `SHA256SUMS` still records the published bytes, and `build.sh --verify` compares content (e.g. `bcftools view -H | sha256sum`). Say which in `PROVENANCE.md`.
- **Tools:** `datasets/_common/environment.yml` (bioconda/conda-forge). Add tools there, never ad hoc in a `build.sh`.
- **Big downloads:** stream and filter (`curl … | tar -x --wildcards …`, `bcftools view -r` / `tabix` on remote indexed files) instead of downloading whole files. Cache shared downloads in `datasets/_common/cache/` (gitignored).
- **Renaming:** the inventory IDs say `CHR22` (`CORE_1KG_HG38_CHR22_GENO`, `CORE_SIM_SUMSTATS_CHR22`, …). Rename them to `…_PANEL_…` in `inventory/src/*_rows.py` (both files) when you build them, rebuild the inventory, and record it.

## Order of work

Each step ends with: `build.sh` + `PROVENANCE.md` (+ `DOWNLOAD.md` where needed) committed, the build run (locally for small data; with the `build-dataset` workflow for large data), the release `<name>-v1` published with `SHA256SUMS`, the inventory row updated (`current_status`, `current_location` = release tag), and `TODO.md` ticked.

1. **Panel + samples.** Run the D1 checks, finalise `regions.bed`, `backbone_chr22_hm3.bed`, `samples.tsv`. Record the numbers. No release yet; these are committed text files.
2. **`_common` downloader:** fetch and subset the 1000G 30x VCFs to the panel + backbone + samples, once, into the cache.
3. **Core genotypes** (`CORE_1KG_HG38_CHR22_GENO` → panel): bed/bim/fam, pgen/pvar/psam, bgen + sample, dosage VCF; also one split per superpopulation. Also covers `REF_1KG_HG38_PLINK` (same files, per-ancestry LD reference): one release, two inventory rows.
4. **Simulated phenotypes/covariates and cohort tables** (`CORE_SIM_PHENO_COVAR`, `SYN_COHORT_TABLES`): planted causal variants in the panel (at least: one common variant in R5, one rare-burden gene in R4, one AFR-specific variant in R6), PCs from the backbone, sex from `samples.tsv`, cohort and survival/exposure columns. Record the planted truth in a `truth.tsv` shipped with the dataset.
5. **Summary stats** (`CORE_SIM_SUMSTATS_CHR22` → panel, `SYN_GWAS_SUMSTATS_HM3`): simulated from the core fixture LD (recipe option B in the inventory) with known h2/rg, in the I/O standard sumstats columns (GWAS-SSF). Where a real effect helps (MR, catalog lookups), slicing a CC0 GWAS Catalog or Open Targets study to the panel is fine. Record study accessions.
6. **References sliced to the panel:** `REF_GRCH38_FASTA`, `REF_ENSEMBL_GENE_COORDS`, `REF_NCBI_GENE_LOC`, `REF_HAPMAP3_B38`, `REF_GWAS_CATALOG`, `REF_MSIGDB` (keep only gene sets touching panel genes, plus a few null sets), `SYN_POSTGWAS_GENE_LISTS`, `SYN_SAIGE_GROUP_FILES`.
7. **VEP cache** (`REF_VEP_CACHE`, feasibility med): stream-extract only the panel bins of the Ensembl 113 GRCh38 cache. Check that VEP 113 runs offline on a panel VCF with it, and that the output has transcripts and consequences, not empty columns.
8. **LD panels** (`REF_PRSCSX_LD_PANELS`): licence is unclear, so first decide `instructions only` vs build. If built, keep only the LD blocks overlapping the panel, EUR + AFR.
9. **Extended tier:** `REF_VEP_LOFTEE`, `REF_LOKI_DB`, `REF_GTEX_PREDICTDB_MODELS`.
10. **Instructions-only rows** (`REF_VEP_CADD`, `REF_VEP_DBNSFP`, `REF_VEP_SPLICEAI`, and any you moved there): `DOWNLOAD.md` + `PROVENANCE.md`, no data.
11. **Existing fixtures** (`SYN_SAIGE_EXTDATA_*`, `REF_PHECODE_DEFINITIONS`, `REF_SEX_SPECIFIC_CODE_LISTS`): copy from their public upstream (not from the LPC), dedupe, publish.
12. **Pre-public checklist** in `TODO.md`: scrub check over the repo, every `PROVENANCE.md` reviewed, `usage.csv` repo names decided (that one is Zach's call: list it and stop, per stop condition 1).

After step 3, steps 4–11 mostly don't depend on each other. If Zach asked for a workflow (multi-agent), run them in parallel, one agent per dataset, each following this file.

## Done check for each dataset

- [ ] `build.sh` runs from a clean checkout with only `environment.yml` tools, `set -euo pipefail`, and writes to `out/`.
- [ ] Rebuilding gives the same `SHA256SUMS` (or `--verify` passes, if bytes can't match).
- [ ] `PROVENANCE.md`: source URLs, versions/release dates, licence, every step, and why the data may be redistributed.
- [ ] Coordinates are inside `regions.bed` / the backbone (or the dataset doesn't use coordinates).
- [ ] Size is within the budget; recorded in the inventory row's `test_size_approx`.
- [ ] Release `<name>-v1` published; the inventory row and `TODO.md` updated; `python3 inventory/src/build.py` passes.
- [ ] Scrub check passes; nothing PMBB-derived.

## The `build-dataset` workflow

`.github/workflows/build-dataset.yml`, started by hand (`gh workflow run build-dataset -f dataset=<name> [-f publish=true -f version=v1]`). It builds `datasets/<name>/` on a GitHub runner with `environment.yml`, checks `SHA256SUMS` if it's committed, uploads `out/` as an artifact, and, with `publish=true`, creates release `<name>-<version>` (refusing if the tag exists). Use it for anything too big or slow to build locally. While the repo is private, runs use the org's Actions minutes, so build small datasets locally.
