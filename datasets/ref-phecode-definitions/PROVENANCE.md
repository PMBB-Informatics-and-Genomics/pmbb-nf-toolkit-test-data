# REF_PHECODE_DEFINITIONS: phecode descriptions and categories (instructions only)

**Storage: instructions only.** No phecode definitions are in this repo or its releases.
Download steps: `DOWNLOAD.md`. CI stand-in: `pheno_descriptions_categories.csv` (and
`pheno_descriptions_categories.x1_x2.csv`) in release `syn-saige-extdata-pheno-v1`, a toy table
with the pipelines' `PHENO,DESCRIPTION,CATEGORY` header for the SAIGE example phenotypes.
BUILD_PLAN step 11.

## What the pipelines need

`pheno_descriptions_file` (SAIGE gene-burden PheWAS: required for plots/report; single-variant
PheWAS and PheWAS meta-analysis: optional): a CSV with columns `PHENO` (phenotype name as in the
association results), `DESCRIPTION`, `CATEGORY`. The phenotyping pipeline can also take phecode
inputs, which needs an ICD → phecode map before the pipeline runs.

## Sources (checked 2026-12-02)

| Item | Value |
|---|---|
| phecodeX | <https://github.com/PheWAS/PhecodeX>, commit `6c5c6f787651c06351fe5a7c558a0a05c7a2f8a7` (2025-09-18). `phecodeX_R_labels.csv` (3,612 phecodes: `phenotype, description, icd10_only, groupnum, group, color`), `phecodeX_R_map.csv` (ICD-9/10-CM → phecodeX), `phecodeX_R_sex.csv`. **No licence** in the repository. |
| phecode 1.2 | PheWAS R package, <https://github.com/PheWAS/PheWAS>, commit `eae96fa5ed3f42e6dc5d22fad09fd7734f0df48f` (v0.99.6-2, 2026-10-13). `data/pheinfo.rda` (1,817 phecodes: `phecode, description, groupnum, group, color`), `data/phecode_map.rda`. Package licence GPL-3 (`DESCRIPTION`). |
| phewascatalog.org | The original phecode 1.2 / phecodeX downloads; no licence stated. |

## Why we don't redistribute it

- **No licence for phecodeX**, the current nomenclature and the one the pipelines are moving to.
  Republishing it, even as a subset, is not clearly allowed; the repo's rule for an unclear
  licence is `instructions only` with a synthetic stand-in (`docs/BUILD_PLAN.md`).
- phecode 1.2 inside the PheWAS R package is GPL-3 and could be republished, but the table
  originates from phewascatalog.org, which states no licence, and core CI does not need real
  descriptions. One rule for both versions keeps it simple. If extended tests ever need real
  phecode 1.2 descriptions, a GPL-3 release built from `pheinfo.rda` is an option.
- **No need in CI.** The pipelines only join the table on `PHENO` for labels and colours; the
  stand-in exercises that path.

## `build.sh`

`build.sh [--prefix STR] [--out DIR] FILE` turns a downloaded `phecodeX_R_labels.csv` or
`pheinfo.rda` into `<DIR>/<phecodeX|phecode12>.pheno_descriptions_categories.csv`:
`PHENO` = phecode (with the optional prefix), `DESCRIPTION` = description, `CATEGORY` = group,
rows in input order, standard CSV quoting. It fails on duplicate phecodes or missing columns.
Reading `.rda` needs `pyreadr` (in the `nftk-test-data` env).

Expected output for the pinned versions above, without `--prefix` (to check a local build):

| Output | Rows | sha256 |
|---|---|---|
| `phecodeX.pheno_descriptions_categories.csv` | 3,612 | `ad2c91d3c8c0ca52391fffc943658515e1c5bc3bd70a37d1c5d3885bd24c7c83` |
| `phecode12.pheno_descriptions_categories.csv` | 1,817 | `c48983f61666f3e7ac8112c8d89bdab304192c0c82f1e940c5c2bb9d2c4330d8` |

Nothing here is derived from PMBB.
