# TODO

The list of datasets to build is [`inventory/datasets.csv`](inventory/datasets.csv). Build the rows with `storage = shared test-data repo release asset` here, and write `DOWNLOAD.md` + `PROVENANCE.md` (no data) for rows with `storage = instructions only`. This file tracks only repo setup and open decisions.

## Repo setup

- [x] Replace `.gitignore` (was the Visual Studio template). Built data and genomic formats are now ignored, so data reaches only release assets, never git.
- [x] Move the test data inventory here from the workbench, with LPC paths and internal findings removed.
- [x] Pick the shared region: a panel of 7 regions + a chr22 backbone instead of one chr22 window (D1 in `docs/DECISIONS.md`, 2026-12-02). Final coordinates are checked in BUILD_PLAN step 1.
- [x] Build plan step 1: finalise `datasets/_common/regions.bed`, `backbone_chr22_hm3.bed`, `samples.tsv` (2026-12-02; `build_panel.sh`, D1.1–D1.6 in `docs/DECISIONS.md`).
- [x] Step 9 follow-up: confirm PredictDB MASHR model genes per panel region (D1.6 used GTEx v8 eGenes as a proxy). Confirmed with real MASHR eQTL models: genes in all 7 regions (D12).
- [x] Build plan step 2: `datasets/_common/fetch_1kg_panel.sh` subsets 1000G 30x to the panel + backbone + 500 samples once, into `datasets/_common/cache/1kg_panel/` (2026-12-02; D2 in `docs/DECISIONS.md`, counts in `datasets/_common/1kg_panel.manifest.tsv`).
- [x] Build plan step 3: core genotypes `core-1kg-hg38-panel-geno` (CORE_1KG_HG38_PANEL_GENO, renamed from `…_CHR22_…`; also serves REF_1KG_HG38_PLINK in CI), release `core-1kg-hg38-panel-geno-v1` (2026-12-02; D3 in `docs/DECISIONS.md`).
- [ ] Follow-up in pipeline repos (not this repo): point CI configs at `core-1kg-hg38-panel-geno-v1` (IDs `chr:pos:ref:alt`, chr-prefixed); the old name `CORE_1KG_HG38_CHR22_GENO` may appear in pipeline docs.
- [x] Build plan step 6 (part): `ref-gwas-catalog` (REF_GWAS_CATALOG), GWAS Catalog 2026-11-19 ontology-annotated associations sliced to the panel, release `ref-gwas-catalog-v1` (2026-12-02; D4 in `docs/DECISIONS.md`). Licence verified: EMBL-EBI Terms of Use (not CC0), redistribution allowed with attribution.
- [ ] Follow-up in Plink_Clump (not this repo): make the GWAS Catalog source a param (e.g. `params.gwas_catalog_file`) in place of the hard-coded `wget https://www.ebi.ac.uk/gwas/api/search/downloads/associations/v1.0.2` in `download_gwas_catalog`; CI points it at `ref-gwas-catalog-v1` `ref_gwas_catalog_panel.zip`.
- [ ] Follow-up in post-GWAS (not this repo): `locus_definition` replication (planned) should use `ref-gwas-catalog-v1` when implemented.
- [x] Build plan step 6 (part): `ref-ensembl-gene-coords` (REF_ENSEMBL_GENE_COORDS), Ensembl 113 genes overlapping the panel, release `ref-ensembl-gene-coords-v1`; `ref-ncbi-gene-loc` (REF_NCBI_GENE_LOC), NCBI RefSeq RS_2024_08 protein-coding genes in MAGMA gene.loc layout, release `ref-ncbi-gene-loc-v1` (2026-12-02; D5 in `docs/DECISIONS.md`).
- [ ] Follow-up in post-GWAS `locus_definition` (not this repo): `regions.annotate_nearest_gene` compares the gene table's `chrom` to an integer `CHR`. Strip or normalise the `chr` prefix so the chr-prefixed REF_ENSEMBL_GENE_COORDS table matches; without this, NEAREST_GENE is None for every locus.
- [ ] Follow-up in post-GWAS `gene_enrichment_magma` and the workbench MAGMA pipeline (not this repo): strip `chr` from the core fixture `.bim` / SNP-location file before `magma --annotate` (MAGMA rejects `chr22`), and point the gene loc param at `ref-ncbi-gene-loc-v1` `NCBI38_RS_2024_08.panel.gene.loc`.
- [ ] Follow-up in SAIGE family (not this repo): `conf/saige_gwas.config` `gene_location_file = /app/NCBI.gene.loc` is not created by the Dockerfile; point it at the `ref-ncbi-gene-loc-v1` asset or delete it. Move the SAIGE ExWAS / Gene-Burden PheWAS `gene_location_file` (production Ensembl 111) and the ExWAS_Meta_Analysis tests to `ref-ensembl-gene-coords-v1` `ensembl113_grch38_panel.genes.tsv` (Ensembl 113).
- [ ] Integrator check: SYN_SAIGE_GROUP_FILES region names must be Ensembl 113 gene_ids present in `ensembl113_grch38_panel.genes.tsv`, so the ExWAS plots can look up coordinates.
- [x] Build plan step 4: `core-sim-pheno-covar` (CORE_SIM_PHENO_COVAR), simulated phenotypes/covariates with planted truth, release `core-sim-pheno-covar-v1`; `syn-cohort-tables` (SYN_COHORT_TABLES), `kg_panel.*` cohort/related/random tables for the core samples + deduplicated `saige_extdata.*` tables, release `syn-cohort-tables-v1` (2026-12-02; D6, D7 in `docs/DECISIONS.md`).
- [ ] Follow-up in Plink_2.0_GWAS (not this repo): point CI/test configs at the release assets and delete the per-test copies: `data_csv` = `core_sim_pheno_covar.csv`, `cohort_sets` = `kg_panel.cohorts.csv`, `related_list` = `kg_panel.related_samplelist.txt`; tests on the SAIGE example genotypes use `saige_extdata.cohorts.csv` and `saige_extdata.related_samplelist.txt`.
- [ ] Follow-up in SAIGE family (not this repo): add a core-fixture test config (`data_csv` = `core_sim_pheno_covar.csv`, `cohort_sets` = `kg_panel.cohorts.csv`, `sex_strat_cohort_list` e.g. `["EUR_F", "EUR_M"]`, `sex_specific_pheno_file` = `sex_specific_phenos.txt`, survival `surv_event` with `event_time_col` `surv_time_days`, exposures `exp_bin`/`exp_cont`); replace the 42+6 copies of the POP1-3 COHORTS.csv with `saige_extdata.cohorts.csv` / `saige_extdata.cohorts.IND_ID.csv` from `syn-cohort-tables-v1`.
- [ ] Follow-up in Plink2_Score (not this repo): `population_subset_file` = `saige_extdata.random_sample_list.txt` (existing test), or `kg_panel.random_sample_list.txt` with the core fixture.
- [ ] Optional inventory follow-up: add SAIGE GWAS, SAIGE GATE and the SAIGE PheWAS modules as optional `data_csv` users of CORE_SIM_PHENO_COVAR in `usage_rows.py` (today only Plink_2.0_GWAS is listed).
- [x] Build plan step 5: `core-sim-sumstats-panel` (CORE_SIM_SUMSTATS_PANEL, renamed from `CORE_SIM_SUMSTATS_CHR22`), release `core-sim-sumstats-panel-v1`; `syn-gwas-sumstats-hm3` (SYN_GWAS_SUMSTATS_HM3), release `syn-gwas-sumstats-hm3-v1` (2026-12-02; D8 in `docs/DECISIONS.md`).
- [ ] Follow-up in the workbench PRScsx test config (not this repo): set `chromosome_list` = [1, 2, 10, 19, 22] (or [22]) and point the descriptor at the `syn-gwas-sumstats-hm3-v1` AFR/EAS/EUR files. The LD panels (step 8) must cover the same chromosomes.
- [ ] Follow-up in the workbench GWAMA_META test configs (not this repo): fetch POP1-3 from `syn-gwas-sumstats-hm3-v1`. File names and columns are unchanged; bin files now have both BETA and OR, and `#CHROM` is chr-prefixed (already stripped by add_chr_pos_to_meta_sumstats).
- [ ] Follow-up in post-GWAS (not this repo): test manifests should point at `core_sim_sumstats_panel.{EUR,AFR}.*.tsv.gz` (GWAS-SSF; SNP = variant_id matches the core LD ref bim IDs). Assert LDSC/Popcorn results against `truth_traits.tsv` / `truth_rg.tsv` by range and sign.
- [ ] Optional: add `env: GH_TOKEN: ${{ github.token }}` to the Build step of `.github/workflows/build-dataset.yml`, so datasets that depend on another release (core-sim-sumstats-panel, syn-gwas-sumstats-hm3) can `gh release download` it instead of rebuilding the core fixture (about 10 min).
- [ ] SYN_GWAMA_META_OUTPUT (later): run GWAMA_META on `syn-gwas-sumstats-hm3` POP1-3 to chain the pipelines.
- [x] Build plan step 6 (part): `ref-grch38-fasta` (REF_GRCH38_FASTA), Ensembl 113 chr1/2/10/19/22 full-length, N outside the panel, chr22 whole, release `ref-grch38-fasta-v1`; `ref-hapmap3-b38` (REF_HAPMAP3_B38), HapMap 3.3 hg38 sites on R1-R7 + chr22 in four layouts, release `ref-hapmap3-b38-v1` (2026-12-02; D9, D10 in `docs/DECISIONS.md`).
- [ ] Follow-up in post-GWAS `ldsc_family` (not this repo): replace the stale LPC `hapmap3_bed` path in config.yaml and tests/test_config.py with `ref_hapmap3_b38_panel.range.txt` from `ref-hapmap3-b38-v1` (plink2 `--extract range` is 1-based; the .bed is 0-based, use it only with `--extract bed0`).
- [ ] Follow-up in the workbench VEP pipeline (not this repo): point the `fastas/Homo_sapiens_assembly38_nochr.fasta` (`--fasta`) param at `ref_grch38_panel.fa.gz` (+ .fai/.gzi) from `ref-grch38-fasta-v1`. It is chr-prefixed, and VEP 113 resolves names with and without chr.
- [ ] Note for whoever ports the legacy `Test_Data/simulate_gwas_sumstats.py`: it reads BED column 2 as POS. With the standard BED, use column 3 (or `.range.txt` column 2).
- [x] Build plan step 8: REF_PRSCSX_LD_PANELS is `instructions only` (`datasets/ref-prscsx-ld-panels/` DOWNLOAD.md + PROVENANCE.md); CI stand-in `core-1kg-hg38-panel-prscsx-ld` (CORE_1KG_HG38_PANEL_PRSCSX_LD), PRS-CSx 1kg layout built from the core 1000G genotypes, release `core-1kg-hg38-panel-prscsx-ld-v1` (2026-12-02; D11 in `docs/DECISIONS.md`).
- [ ] Follow-up in the PRScsx pipeline repo (not this repo): (1) point CI `ld_directory` at `core-1kg-hg38-panel-prscsx-ld-v1` with `ld_panel_type=1kg`, downloading `snpinfo_mult_1kg_hm3` + `ldblk_1kg_{eur,afr,eas}.tar.gz`, and use `--chrom` with the region chromosomes (e.g. 1,19) for a fast run; (2) remove the 669 MB of real 1KG chr21-22 hdf5 from `test_data` (a history rewrite needs the owner's OK); (3) test sumstats should cover the 22,232 stand-in SNPs that are in the container b37/b38 map; (4) pin the PRScsx clone in the Dockerfile (e.g. commit bdf5f30e5e5e9aa9f357ec31b4d0eca7d155e9a8, which the stand-in was tested with).
- [ ] Build plan step 9: REF_GTEX_PREDICTDB_MODELS recipe committed (`datasets/ref-gtex-predictdb-models`, D12). Zenodo 403s the local network, so it is built on a GitHub runner: `gh workflow run build-dataset -f dataset=ref-gtex-predictdb-models`; commit `SHA256SUMS` and the manifest from the artifact; then publish with `-f publish=true -f version=v1`; then set the inventory row to `exists in repo` / `release ref-gtex-predictdb-models-v1`.
- [ ] Follow-up in post-GWAS `twas_swas_predixcan` (not this repo): use `ref-gtex-predictdb-models-v1` (models under `eqtl/mashr` and `sqtl/mashr`); harmonise sumstats IDs to the varID form `chr<N>_<POS>_<REF>_<ALT>_b38`.
- [ ] Follow-up in predixcan-pmbbv4 (not this repo): optional extended-tier real-format test with `eqtl/mashr/mashr_Whole_Blood.db` against the core fixture VCF.
- [x] `build-dataset` workflow: builds one dataset on a runner, checks `SHA256SUMS`, optionally publishes the release (2026-12-02).
- [ ] Optional: a scheduled run of `build-dataset` over all datasets, so that the recipes keep working.
- [ ] Optional: a CI job that runs `inventory/src/build.py` and the overhaul scrub check on every push.

## Before making the repo public

- [ ] Check every `PROVENANCE.md` and every release asset: public sources only, nothing PMBB-derived.
- [ ] `inventory/usage.csv` names repos that are not published (`achilles-tendinopathy-post-gwas`, `predixcan-pmbbv4`). Decide whether those names can be public, or replace them with generic labels.
- [ ] Run the overhaul scrub check over the whole repo.
- [ ] Review `datasets/ref-prscsx-ld-panels/PROVENANCE.md` and `datasets/core-1kg-hg38-panel-prscsx-ld/PROVENANCE.md`.

## Open decisions

- [x] Small-dataset limit: 50 MB total per in-repo dataset (decided 2026-12-01; inventory README and overhaul plan updated).
- [ ] VEP cache licence and redistribution terms for a cut-down cache.
- [x] PRS-CSx LD panels: redistribution terms are unstated, so `instructions only` with our own 1000G-built CI stand-in (D11, 2026-12-02). Optional: ask the PRS-CS(x) authors whether the 1KG panels may be redistributed; if yes, a GRCh37 slice could become a new release.
- [ ] PGS Catalog score licences: pick a score with a permissive licence.
- [ ] Phecode definitions (PhecodeX has no licence): keep toy CSVs until it is clarified.
