# Provenance: `syn-cohort-tables` (SYN_COHORT_TABLES)

Cohort membership tables (one 0/1 column per cohort), related-sample lists and random-sample lists, the `cohort_sets`, `related_list` and `population_subset_file` inputs of Plink_2.0_GWAS, the SAIGE family and Plink2_Score. BUILD_PLAN step 4. No coordinates.

Release: `syn-cohort-tables-v1`. Rebuild: `conda activate nftk-test-data && datasets/syn-cohort-tables/build.sh` (seconds). `build.sh --verify` rebuilds into a temp dir and diffs against the committed `SHA256SUMS`. Rebuilds are byte-identical.

There are two sets of files in one release:

- **`kg_panel.*`** (new) is for the 500 core-fixture samples (`datasets/_common/samples.tsv`, release `core-1kg-hg38-panel-geno-v1`). Use it with `core-sim-pheno-covar-v1`.
- **`saige_extdata.*`** (existing) holds the tables the pipeline tests use today with the SAIGE package example genotypes (IDs `1a1` … `1a1000`, fake positions). They are copied byte for byte from the public pipeline repos, so pipeline repos can drop their many copies.

## Files

| File | What |
|---|---|
| `kg_panel.cohorts.csv` | `IID` + 18 cohort columns (0/1): `ALL`, `ALL_F`, `ALL_M`, and `{ANC}_ALL`, `{ANC}_F`, `{ANC}_M` for ANC in AFR AMR EAS EUR SAS. Built from `samples.tsv` superpopulation and sex. 500 rows in `samples.tsv` order. Sizes: ALL 500, ALL_F/ALL_M 250, `{ANC}_ALL` 100, `{ANC}_F`/`{ANC}_M` 50. For `sex_strat_cohort_list`, use the `_F`/`_M` cohorts. |
| `kg_panel.related_samplelist.txt` | 10 IIDs, one per line, no header (2 per superpopulation). **These are not real relatives.** The 1000G phase-3 2,504 set is unrelated by design, and KING on the panel only flags pairs that share admixture across superpopulations. The list just exercises the `related_list` / `--remove` path. |
| `kg_panel.random_sample_list.txt` | `#FID<TAB>IID` header + 400 samples (80 per superpopulation), FID = IID. For Plink2_Score `population_subset_file` (`population_subset_file_id_col: 'IID'` or `'1'`, delimiter tab). |
| `saige_extdata.cohorts.csv` | `IID,POP1,POP2,POP3` for the 1,000 SAIGE example samples. Upstream name `pheno_1000samples.txt_withdosages_withBothTraitTypes.COHORTS.csv` (id column `IID`). |
| `saige_extdata.cohorts.IND_ID.csv` | The same table with id column `IND_ID` (used by the SAIGE-GATE survival tests, whose `data_csv` uses `IND_ID`). Otherwise identical. |
| `saige_extdata.related_samplelist.txt` | 13 IIDs, no header. Upstream `related_samplelist.txt` (Plink_2.0_GWAS bfile test). |
| `saige_extdata.random_sample_list.txt` | `#FID<TAB>IID` + 777 samples. Upstream `genotype_100markers.random_sample_list.txt` (Plink2_Score). |
| `SHA256SUMS` | Checksums of every asset above. |

## How the `kg_panel` files are made

`make_kg_cohorts.py` reads `datasets/_common/samples.tsv`. Cohort columns come straight from the superpopulation and sex columns. The related and random lists pick samples within each superpopulation by ranking `sha256("nftk-cohort-v1:<purpose>:<sample>")` (purpose = `related` or `random`) and taking the lowest 2 or 80. Samples are written in `samples.tsv` order. This is the same seeded-hash method as `samples.tsv` itself (decision D1.4). It needs no random-number library, so the result is the same on any Python version. `build.sh` then checks that there are 500 rows and that each sample belongs to exactly ALL + one sex + one superpopulation + one superpopulation×sex cohort, and it checks the list sizes.

## Sources

| Source | URL (pinned commit) | Licence | Used for |
|---|---|---|---|
| `datasets/_common/samples.tsv` (1000 Genomes sample IDs, superpopulation, sex; see `datasets/_common/PROVENANCE.md`) | this repo | IGSR open data | `kg_panel.*` |
| PMBB nf-toolkit Plink 2.0 GWAS (public) | `https://raw.githubusercontent.com/PMBB-Informatics-and-Genomics/pmbb-nf-toolkit-plink-2.0-gwas/3fb77ea3bf32f4a3d10e92ec310a224db323f30c/test_data/test_config_bfile_no_annot_with_relateds/Input/{pheno_1000samples.txt_withdosages_withBothTraitTypes.COHORTS.csv,related_samplelist.txt}` | our own work (PMBB Informatics; the repo has no LICENSE file; the sister repos are MIT) | `saige_extdata.cohorts.csv`, `saige_extdata.related_samplelist.txt` |
| PMBB nf-toolkit SAIGE family (public, MIT) | `https://raw.githubusercontent.com/PMBB-Informatics-and-Genomics/pmbb-nf-toolkit-saige-family/b4d489187efe2f7235e80e19e0a4d5b2483ae7e4/test_data/SGATE/test_config_plink_with_survival_and_quant_with_GRM/Input/pheno_1000samples.txt_withdosages_withBothTraitTypes.COHORTS.csv` | MIT | `saige_extdata.cohorts.IND_ID.csv` |
| PMBB nf-toolkit Plink2 Score (public, MIT) | `https://raw.githubusercontent.com/PMBB-Informatics-and-Genomics/pmbb-nf-toolkit-plink2-score/656ffb1e6fd3e79cd018119bdfe00c08333a0a21/test_data/test_config_basic_tests/Input/genotype_100markers.random_sample_list.txt` | MIT | `saige_extdata.random_sample_list.txt` |

`build.sh` pins each upstream file by sha256 (in the script) and caches it in `datasets/_common/cache/syn-cohort-tables/`. **Deduplication:** the pipeline repos hold 42 copies of the `IID` cohorts table (all identical), 6 of the `IND_ID` variant, 5 of the related list and 4 of the random list (counted across the local pipeline and legacy workbench checkouts on 2026-12-02). Each is published here once.

**Why redistribution is allowed:** the `saige_extdata.*` tables are synthetic test files written by our group for the SAIGE package example samples (IDs `1a…`, no real people). They are already public in the repos above. The `kg_panel.*` files contain only public 1000 Genomes sample IDs, superpopulation and sex, which are IGSR open data. Nothing is derived from PMBB.
