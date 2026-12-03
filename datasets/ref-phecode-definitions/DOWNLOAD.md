# REF_PHECODE_DEFINITIONS: how to get real phecode descriptions

This repo does not publish phecode definitions (see `PROVENANCE.md` for why). CI uses the
synthetic stand-in `pheno_descriptions_categories.csv` from release `syn-saige-extdata-pheno-v1`
(same `PHENO,DESCRIPTION,CATEGORY` header). For real PheWAS plots and reports, download the
definitions yourself; no account is needed.

1. Pick the phecode version your phenotypes use, and download one file:
   - **phecodeX:** `phecodeX_R_labels.csv` from <https://github.com/PheWAS/PhecodeX>.
   - **phecode 1.2:** `data/pheinfo.rda` from the PheWAS R package, <https://github.com/PheWAS/PheWAS>.
2. With the `nftk-test-data` conda env active, run
   `datasets/ref-phecode-definitions/build.sh [--prefix phe_] <downloaded file>`.
   Use `--prefix` only if your phenotype columns carry a prefix before the phecode.
3. Pass the result, `out/phecodeX.pheno_descriptions_categories.csv` or
   `out/phecode12.pheno_descriptions_categories.csv`, as `pheno_descriptions_file` to the SAIGE
   gene-burden PheWAS, single-variant PheWAS or PheWAS meta-analysis pipeline.

ICD → phecode maps (to make phecode phenotypes before the phenotyping pipeline) come from the
same places: `phecodeX_R_map.csv` (PhecodeX) or `data/phecode_map.rda` (PheWAS R package). Use
them as downloaded.
