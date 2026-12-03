# Provenance: `ref-sex-specific-code-lists` (REF_SEX_SPECIFIC_CODE_LISTS)

Sex-specific phenotype code lists for four vocabularies: phecode 1.2, phecodeX v1.1, ICD-10-CM (FY2025) and ICD-9-CM (v32). Two forms of one source of truth: the phenotyping pipeline's restriction YAMLs (`--filter_config`), and the plain lists the SAIGE family and Plink_2.0_GWAS pipelines read as `sex_specific_pheno_file`. BUILD_PLAN step 11. No coordinates.

Release: `ref-sex-specific-code-lists-v1`, 12 assets + `SHA256SUMS`, 260 KB. Rebuild: `conda activate nftk-test-data && datasets/ref-sex-specific-code-lists/build.sh` (under a minute; downloads ≈ 3.5 MB once). `build.sh --verify` rebuilds into a temp dir and diffs against the committed `SHA256SUMS`. Rebuilds are byte-identical (pinned inputs, sorted output, no randomness).

## Files

For each vocabulary `<v>` in `icd9`, `icd10`, `phecode12`, `phecodeX`:

| File | What |
|---|---|
| `sex_specific_<v>.yaml` | The phenotyping pipeline's `community/sex_specific/<v>.yaml`, unchanged: a `restrictions:` block of glob keys → `{covariate: SEX, level: "0"}` (female) or `"1"` (male). Header comments say how each list was derived and what was left out (breast codes, sex-chromosome conditions, …). |
| `sex_specific_<v>.pheno_list.txt` | Every code the YAML's keys match, one per line, sorted (C locale). For `sex_specific_pheno_file`: phenotypes run only in sex-stratified cohorts, skipped in `_ALL` cohorts. |
| `sex_specific_<v>.codes.tsv` | `code`, `sex` (female/male), `yaml_key` (first YAML key that matched). |

Counts (female + male codes): phecodeX 241 + 64 of 3,612; phecode 1.2 110 + 33 of 1,817; ICD-10-CM 4,024 + 452 of 97,584 codes in the FY2025 order file; ICD-9-CM 2,088 codes (1,915 + 173) of 17,553 (billable codes plus their 3- and 4-character parents).

Codes are written the way the phenotyping pipeline names its output columns: phecodes as in the source (`CA_106.1`, `618.1`), ICD codes dotted (`N70.01`, `016.61`, `E870.0`). If your phenotype columns use a prefix (e.g. `phe_`), add it to every line.

## How it is made

1. `build.sh` downloads the pinned inputs below into `datasets/_common/cache/sex-specific-code-lists/src/` and checks each sha256. For the CMS zips it pins the sha256 of the member file it reads, not of the zip.
2. It copies the four YAMLs to `out/` unchanged.
3. `scripts/make_lists.py` expands each YAML key with `fnmatch` (case-sensitive, `*`, `[…]`) against the full code set of its vocabulary:
   - phecodeX: the `phecode` column of `phecodeX_R_sex.csv` (3,612 codes);
   - phecode 1.2: the `phecode` column of the PheWAS R package's `sex_restriction` table (1,817 codes);
   - ICD-10-CM: every code in the CMS FY2025 order file (`icd10cm_order_2025.txt`, header and billable codes), dotted after 3 characters;
   - ICD-9-CM: every code in CMS v32 `CMS32_DESC_LONG_DX.txt` (billable) plus its 3- and 4-character parents, dotted after 3 characters (E codes after 4).
4. Checks (the build fails otherwise): every key matches at least one code; no code is both female and male; the phecodeX and phecode 1.2 counts equal the numbers in the YAML headers (241/64 and 110/33), which confirms the YAML globs reproduce the upstream sex flags exactly (minus the documented breast exclusions).
5. Writes the lists, the TSVs and `SHA256SUMS`.

The code sets in step 3 are build-time inputs only. None of them, and nothing else from PhecodeX, the PheWAS R package or CMS beyond the code identifiers in the lists, is published.

## Sources

| Source | Pinned version | Licence | Used for |
|---|---|---|---|
| PMBB nf-toolkit phenotyping, <https://github.com/PMBB-Informatics-and-Genomics/pmbb-nf-toolkit-phenotyping>, `community/sex_specific/{icd9,icd10,phecode12,phecodeX}.yaml` | commit `8bbec64932ec2a32c9c20d7045d7c3da640cc6ee` (main, 2026-11-30); sha256 in `build.sh` | MIT (our own work) | published YAMLs; source of truth for the lists |
| PhecodeX, <https://github.com/PheWAS/PhecodeX>, `phecodeX_R_sex.csv` | commit `6c5c6f787651c06351fe5a7c558a0a05c7a2f8a7` (2025-09-18) | no licence stated | code set for expanding phecodeX keys (build time only) |
| PheWAS R package, <https://github.com/PheWAS/PheWAS>, `data/sex_restriction.RData` (v0.99.6-2) | commit `eae96fa5ed3f42e6dc5d22fad09fd7734f0df48f` (2026-10-13) | GPL-3 (`DESCRIPTION`) | code set for expanding phecode 1.2 keys (build time only) |
| CMS ICD-10-CM FY2025 code descriptions in tabular order, <https://www.cms.gov/files/zip/2025-code-descriptions-tabular-order.zip>, member `icd10cm_order_2025.txt` | FY2025 (files dated 2024-06-28) | US government work, public domain | ICD-10-CM code set (build time only) |
| CMS ICD-9-CM v32 master descriptions, <https://www.cms.gov/medicare/coding/icd9providerdiagnosticcodes/downloads/icd-9-cm-v32-master-descriptions.zip>, member `CMS32_DESC_LONG_DX.txt` | v32 (final ICD-9-CM release, FY2015) | US government work, public domain | ICD-9-CM code set (build time only) |

## Why redistribution is allowed

The YAMLs are our own MIT-licensed files, already public in the phenotyping repo. The lists contain only code identifiers and a female/male flag. ICD-9-CM and ICD-10-CM codes are US government works in the public domain. The phecode identifiers and their sex flags are facts already encoded in our public YAMLs; no PhecodeX or PheWAS file (descriptions, maps, the flag tables themselves) is copied into the release. Nothing is derived from PMBB.

The inventory marked this row `redistributable = unclear` because of PhecodeX's missing licence. Publishing identifiers only, derived from our own public YAMLs, resolves that (see the decision entry in `docs/DECISIONS.md`).
