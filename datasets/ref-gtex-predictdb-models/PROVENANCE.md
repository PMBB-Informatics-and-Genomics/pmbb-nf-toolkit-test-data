# Provenance: `ref-gtex-predictdb-models` (REF_GTEX_PREDICTDB_MODELS)

GTEx v8 **MASHR** PredictDB transcriptome models (eQTL **and** sQTL) with their covariances, cut down to the region panel R1–R7 for **3 tissues** (Whole_Blood, Liver, Adipose_Subcutaneous). Same file formats, schema and layout as upstream, so PrediXcan / S-PrediXcan / S-MultiXcan read them unchanged. BUILD_PLAN step 9 (extended tier).

Release: `ref-gtex-predictdb-models-v1`. Rebuild: `conda activate nftk-test-data && datasets/ref-gtex-predictdb-models/build.sh` (downloads about 980 MB from Zenodo once into `datasets/_common/cache/predictdb/`; the filtering takes under a minute). `build.sh --verify` rebuilds into a temp dir and diffs against the committed `SHA256SUMS`.

Zenodo answers some networks with HTTP 403 ("unusual traffic"). Where that happens, build on a GitHub runner: `gh workflow run build-dataset -f dataset=ref-gtex-predictdb-models`. The script fetches only from the official Zenodo record and checks every file's size and md5 against the record.

## Files

| Asset | What |
|---|---|
| `gtex_v8_mashr_panel.tar.gz` | Deterministic tarball in the upstream layout (see below). |
| `gtex_v8_mashr_panel.manifest.tsv` | Counts per tissue and model type, the per-region gene census over all 49 upstream eQTL tissues, and a content sha256 of every `.txt.gz` (also committed as `manifest.tsv`). |
| `SHA256SUMS` | Checksums of the assets above. |

Tarball contents (extracts like the upstream `mashr_eqtl.tar` / `mashr_sqtl.tar`, so pipelines point `--model_db_path` at `eqtl/mashr/mashr_<Tissue>.db` and `--covariance` at the matching `.txt.gz`; S-MultiXcan uses `--models_folder eqtl/mashr --models_name_pattern "mashr_(.*).db"`):

```
README.upstream.md                                         upstream Zenodo README (citation, file descriptions)
eqtl/mashr/mashr_{Whole_Blood,Liver,Adipose_Subcutaneous}.db       expression models (sqlite: weights, extra)
eqtl/mashr/mashr_{Whole_Blood,Liver,Adipose_Subcutaneous}.txt.gz   S-PrediXcan SNP covariance
sqtl/mashr/mashr_{...}.db, .txt.gz                                 splicing (intron excision) models + covariance
gtex_v8_expression_mashr_snp_smultixcan_covariance.txt.gz          S-MultiXcan covariance, expression
gtex_v8_splicing_mashr_snp_smultixcan_covariance.txt.gz            S-MultiXcan covariance, splicing
```

## Contents

- **Variant IDs** are the PredictDB `varID`s, `chr<N>_<POS>_<REF>_<ALT>_b38` (GRCh38, chr-prefixed); `rsid` column holds dbSNP rsIDs as upstream. To match the core genotype fixture (`chr<N>:<POS>:<REF>:<ALT>`), replace `_` with `:` and drop `_b38`. On Whole_Blood eQTL, 192 of the 194 panel model weights (110 of 111 genes) match a variant in `core-1kg-hg38-panel-geno-v1`.
- **Gene selection:** a gene (or intron, for sQTL) is kept only if **all** its weights lie inside `regions.bed` (R1–R7). Kept models are therefore exactly the upstream models; genes with some weights outside the panel are dropped, not truncated (counted in the manifest as `genes_partly_outside_panel_dropped`). No chr22 backbone positions are used: MASHR models are local cis models and the regions hold the anchor genes.
- **Tables** `weights` and `extra` are copied row-for-row for the kept genes (`extra."n.snps.in.model"` stays correct because whole models are kept), with the upstream `CREATE TABLE` / `CREATE INDEX` statements, rows sorted, `VACUUM`ed.
- **Per-tissue covariances:** the upstream rows (`GENE RSID1 RSID2 VALUE`, space-separated, upstream order) for the kept genes.
- **S-MultiXcan covariances:** rows for genes kept in any of the 3 tissues (eQTL list for expression, sQTL list for splicing) whose two variants both lie inside `regions.bed`.
- Counts (v1, `manifest.tsv`): eQTL genes/weights Whole_Blood 111/194, Liver 112/168, Adipose_Subcutaneous 114/200; sQTL introns/weights Whole_Blood 201/262, Liver 240/291, Adipose_Subcutaneous 318/410; S-MultiXcan covariance rows expression 20,029, splicing 2,806. Genes dropped because some weights lie outside the panel: eQTL 1/2/4, sQTL 0/0/1. All 49 eQTL tissues: genes fully inside each region R1 6, R2 18, R3 12, R4 35, R5 71, R6 19, R7 15. Measured on the real Whole_Blood eQTL model: 111 genes, 194 weights, including the anchor genes PCSK9, TCF7L2, LDLR, APOE, TOMM40, APOC1, APOL1, MYH9 and SAMM50. Real MASHR eQTL models have genes in all 7 regions (Whole_Blood + Brain_Hypothalamus: R1 2, R2 11, R3 10, R4 30, R5 57, R6 13, R7 13), which confirms the D1 check "a PredictDB MASHR model gene in ≥ 3 regions" (D1.6 follow-up).
- Size (v1): `gtex_v8_mashr_panel.tar.gz` 480 KB, manifest 2.7 KB. Built on a GitHub runner (build-dataset workflow) because Zenodo returns 403 to the local network.

## Source

| Source | URL | Version | Licence | Used for |
|---|---|---|---|---|
| "GWAS and GTEx QTL integration" (Barbeira et al.; PredictDB GTEx v8 MASHR models), Zenodo DOI 10.5281/zenodo.3518299 | `https://zenodo.org/records/3518299/files/<file>?download=1` | v1, published 2019-10-24 | **CC BY 4.0** | everything |

Files fetched (size in bytes, md5 as published by the Zenodo record; `build.sh` checks both):

| File | Bytes | md5 |
|---|---|---|
| `mashr_eqtl.tar` | 262,092,800 | `87f3470bf2676043c748b684fb35fa7d` |
| `mashr_sqtl.tar` | 668,825,600 | `fa9167cfd2a9699f9f58ad04781e9576` |
| `gtex_v8_expression_mashr_snp_smultixcan_covariance.txt.gz` | 34,851,462 | `dda0eedeb842cfc272e76ad432753d73` |
| `gtex_v8_splicing_mashr_snp_smultixcan_covariance.txt.gz` | 12,221,486 | `443d7912cfa248fa7bb06e9b988217ed` |
| `README.md` | 7,479 | `8ae69f25c12e164f4edea27ea1eb555c` |

predictdb.org (GTEx v8 models page) links to this record and states "Text and figures are licensed under Creative Commons Attribution CC BY 4.0". The Zenodo record's licence field is `cc-by-4.0`.

**Citation (required by CC BY and asked for by the authors):** Barbeira AN, Bonazzola R, Gamazon ER, et al. *Exploiting the GTEx resources to decipher the mechanisms at GWAS loci.* Genome Biology 22, 49 (2021), and the record's preprint *Widespread dose-dependent effects of RNA expression and splicing on complex diseases and traits* (doi:10.1101/814350). Data: GTEx Consortium, v8. Models: PredictDB team (Im lab).

**Why redistribution is allowed:** CC BY 4.0 permits sharing and adapting (including subsetting) with attribution. Attribution is given here and the upstream README ships inside the tarball. The models hold only summary-level weights and SNP covariances published by the authors; they are not individual-level GTEx data. Nothing is derived from PMBB.

## Steps (`build.sh`)

1. Fetch the five files above from Zenodo into `datasets/_common/cache/predictdb/` (skipped when cached with the right size and md5).
2. For `eqtl` and `sqtl`: extract `mashr_<T>.db` and `mashr_<T>.txt.gz` for T in Whole_Blood, Liver, Adipose_Subcutaneous.
3. `scripts/filter_models.py models` (run with `python3 -I`): keep genes whose weights all lie in `regions.bed`; write a fresh sqlite db with the upstream schema and sorted rows; filter the covariance to those genes; `bgzip`.
4. `scripts/filter_models.py mxcov`: filter both S-MultiXcan covariances to the kept genes and panel variants; `bgzip`.
5. `scripts/filter_models.py census` over all 49 eQTL dbs: genes with weights per region (manifest only).
6. `tar --sort=name --mtime=@0 --owner=0 --group=0 --numeric-owner --format=gnu | bgzip`; write the manifest and `SHA256SUMS`.

**Reproducibility:** rebuilds give byte-identical assets (sqlite file written from sorted rows and `VACUUM`ed, bgzip, normalised tar metadata). The upstream tar's owner names are not carried over. `SHA256SUMS` records the published bytes; the manifest also carries content hashes of the decompressed covariance files, in case a different sqlite/htslib version changes container bytes.
