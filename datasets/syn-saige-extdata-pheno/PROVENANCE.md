# Provenance: `syn-saige-extdata-pheno` (SYN_SAIGE_EXTDATA_PHENO)

Phenotype and covariate tables for the SAIGE package's example samples (IDs `1a1` … `1a1000`, simulated), plus the small test variants the SAIGE family and Plink_2.0_GWAS tests use: survival, exposures, missing-data edge cases, phenotype lists and a toy phenotype-description table. One copy of each file. BUILD_PLAN step 11. Use with `syn-saige-extdata-geno-v1` (genotypes) and `syn-cohort-tables-v1` (`saige_extdata.cohorts*.csv`, which are not repeated here). No coordinates.

Release: `syn-saige-extdata-pheno-v1`, 13 assets + `SHA256SUMS`, 0.6 MB. Rebuild: `conda activate nftk-test-data && datasets/syn-saige-extdata-pheno/build.sh` (seconds). `build.sh --verify` rebuilds into a temp dir and diffs against the committed `SHA256SUMS`. Rebuilds are byte-identical: every file is copied from a pinned commit and checked against the sha256 in `manifest.tsv`.

## Files

| File | Rows | What | Used by |
|---|---|---|---|
| `pheno_1000samples.txt_withdosages_withBothTraitTypes.txt` | 1,000 | SAIGE original, space-delimited: `y_quantitative y_binary x1 x2 IID a1..a10` | source of the CSVs below |
| `pheno_1000samples_survival.txt` | 1,000 | SAIGE original, tab-delimited survival table (`survTime`, `casecontrol`, `censorTime`, `IND_ID`, …) | source of the survival tables below |
| `pheno_1000samples.txt_withdosages_withBothTraitTypes.csv` | 1,000 | `IID,y_quantitative,y_binary,x1,x2,a1..a10`, with 3 cells blanked (1a11 `y_binary`, 1a12 `y_quantitative`, 1a13 `x1`) to exercise missing-value handling | SAIGE family `data_csv` (12 test configs) |
| `pheno_1000samples.txt_withdosages_withBothTraitTypes.complete.csv` | 1,000 | the same table without the blanked cells (exact CSV reformat of the SAIGE `.txt`) | Plink_2.0_GWAS `data_csv` |
| `pheno_1000samples_POP2_binary_all_missing.csv` | 1,000 | the complete table with `y_binary` blank for all 486 POP2 samples (`saige_extdata.cohorts.csv`) | SAIGE ExWAS missing-data test |
| `pheno_1000samples_with_exposures.csv` | 1,000 | the 3-blank table plus `exp_bin, exp_cont, exp_bin2, exp_bin3, exp_bin4` | SAIGE exposure PheWAS (`bin_exposure_list`, `cont_exposure_list`) |
| `pheno_1000samples_survival_with_binary.txt` | 1,000 | CSV survival table (`IND_ID` ids) + `x_binary` | SAIGE-GATE bgen test (`survival_pheno_list`, `event_time_col`) |
| `pheno_1000samples_survival_with_quant.txt` | 1,000 | CSV survival table (leading index column) + `y_quantitative` | SAIGE-GATE plink test |
| `pheno_1000samples.txt_withdosages_withBothTraitTypes.bin_pheno_list_file.txt` | 1 | `y_binary` | `bin_pheno_list_file` |
| `pheno_1000samples.txt_withdosages_withBothTraitTypes.quant_pheno_list_file.txt` | 1 | `y_quantitative` | `quant_pheno_list_file` |
| `pheno_descriptions_categories.csv` | 2 | `PHENO,DESCRIPTION,CATEGORY` for `y_binary`, `y_quantitative`. **Synthetic stand-in for `REF_PHECODE_DEFINITIONS`** (same header as the real phecode table that `ref-phecode-definitions/build.sh` makes) | gene-burden / single-variant PheWAS `pheno_descriptions_file` |
| `pheno_descriptions_categories.x1_x2.csv` | 2 | the same for `x1`, `x2` (the variant the single-variant PheWAS tests use) | single-variant PheWAS tests |
| `SAIGE_LICENSE_GPL-3.0.txt` | | SAIGE's licence text (GPL-3.0), shipped with the data as GPL requires | |

## How it is made

`build.sh` reads `manifest.tsv` (`out_name`, `sha256`, `source`, `path`), downloads each file from its pinned commit into `datasets/_common/cache/saige-extdata/by-sha256/` (once), checks its sha256, copies it to `out/` under `out_name`, checks that every per-sample table has 1,000 rows, and writes `SHA256SUMS`. The test variants were hand-edited in the pipeline repos (blanked cells, added columns), so they are pinned copies, not regenerated.

## Sources

| Source | Pinned commit | Licence | Files (`source` in `manifest.tsv`) |
|---|---|---|---|
| SAIGE, <https://github.com/saigegit/SAIGE>, `extdata/input/` (package v1.5.3) | `99f9346fb7c79841db490c81b5bcb7bf751b9df7` (main, 2026-11-18) | GPL-3.0 | `SAIGE`: the two `.txt` originals; `SAIGE_ROOT`: `LICENSE` |
| PMBB nf-toolkit SAIGE family, <https://github.com/PMBB-Informatics-and-Genomics/pmbb-nf-toolkit-saige-family>, `test_data/` | `b4d489187efe2f7235e80e19e0a4d5b2483ae7e4` (main, 2026-11-30) | repo MIT; derived from SAIGE extdata, so GPL-3.0 applies | `SFAM`: the CSVs, survival tables, lists, description tables |
| PMBB nf-toolkit Plink 2.0 GWAS, <https://github.com/PMBB-Informatics-and-Genomics/pmbb-nf-toolkit-plink-2.0-gwas>, `test_data/` | `3fb77ea3bf32f4a3d10e92ec310a224db323f30c` (main) | our own work (no LICENSE file; sister repos MIT); derived from SAIGE extdata, so GPL-3.0 applies | `P2GWAS`: `….complete.csv` |

## Deduplication (checked 2026-12-02)

Across the SAIGE family repo (`test_data/`) and the Plink_2.0_GWAS repo there are 14 copies of the two phenotype CSV variants, 6 of the pheno-list files and 4 of the description tables; each distinct file is published once here. Names that had two different contents are split: the Plink_2.0_GWAS copy of `…withBothTraitTypes.csv` (no blanks) is published as `….complete.csv`, and the single-variant PheWAS copy of `pheno_descriptions_categories.csv` as `pheno_descriptions_categories.x1_x2.csv`. Two copies of `…quant_pheno_list_file.txt` differed only by a trailing newline; the one with the newline is published. Not here: cohort tables (`syn-cohort-tables-v1`), PheWAS-meta fixture files (`SYN_PHEWAS_META_FIXTURE`, stays in the pipeline repo).

## Why redistribution is allowed

SAIGE's example phenotypes are published under GPL-3.0, which allows redistribution with the licence text (shipped as `SAIGE_LICENSE_GPL-3.0.txt`). The test variants are already public in our own pipeline repos. Every value and sample ID is simulated; nothing is derived from PMBB or any real person.
