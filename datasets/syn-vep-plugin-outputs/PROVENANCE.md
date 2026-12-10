# Provenance: `syn-vep-plugin-outputs` (SYN_VEP_PLUGIN_OUTPUTS)

**Synthetic. Every score in this dataset is fabricated** (see `NOTICE.txt`, shipped with the release). These are stand-ins for the licensed VEP plugin data (CADD v1.7, dbNSFP 4.9a, SpliceAI v1.3), which may not be redistributed (`datasets/ref-vep-{cadd,dbnsfp,spliceai}`, D19). They use the real file names and layouts, are bgzipped and tabix-indexed, and cover exactly the `syn-vep-input-v1` variants, so the real VEP 113 plugins read them in CI and the pipeline's group-file masks have hits. Decision D32 in `docs/DECISIONS.md`.

Release: `syn-vep-plugin-outputs-v1`. Rebuild: `conda run --no-capture-output -n nftk-test-data datasets/syn-vep-plugin-outputs/build.sh` (about 10 s once cached). `--verify` rebuilds into a temp dir and diffs against `SHA256SUMS` (byte-identical rebuild checked 2026-12-09). `--check` runs VEP 113 with the three plugins and writes `vep_check.md`. Built 2026-12-09.

## Sources

| What | Value |
|---|---|
| Variants | `variants.tsv` of `syn-vep-input-v1` (local `datasets/syn-vep-input/out/` if it matches that dataset's `SHA256SUMS`, else downloaded from the release) |
| Gene models | Ensembl 113 GFF3 `https://ftp.ensembl.org/pub/release-113/gff3/homo_sapiens/Homo_sapiens.GRCh38.113.chromosome.{1,2,10,19,22}.gff3.gz` (sha256-pinned, same pins as `syn-saige-group-files`). Licence: Ensembl, no restrictions. |
| Reference | `ref_grch38_panel.fa.gz` (+ `.fai`/`.gzi`) of `ref-grch38-fasta-v1` (same local-or-release rule), used only by `bcftools csq` |
| Scores | fabricated by `scripts/make_plugin_files.py`; no CADD, dbNSFP, REVEL, SIFT, PolyPhen-2, LRT, MutationTaster, AlphaMissense or SpliceAI data was read or used |
| File layouts | from the "Format (for the synthetic stand-in)" sections of `datasets/ref-vep-{cadd,dbnsfp,spliceai}/PROVENANCE.md` and the VEP_plugins release/113 plugin code (`CADD.pm`, `dbNSFP.pm`, `SpliceAI.pm`) |
| Tools | bcftools / htslib 1.25, Python 3.12 (stdlib only) |

**Why redistribution is allowed:** the scores are made up here (MIT, like the repo's scripts); the coordinates and alleles come from `syn-vep-input` (1000 Genomes, open; ClinVar, public domain) and the gene, transcript and protein IDs and amino-acid changes from Ensembl 113 (no restrictions). Nothing is copied or derived from the licensed score files, and nothing is derived from PMBB data.

## Steps (`build.sh`, `scripts/make_plugin_files.py`; Python run with `-I`)

1. Alleles to score: every SNV position of `syn-vep-input` with all three ALT alleles (as CADD, dbNSFP and SpliceAI list every possible substitution), and every indel as is. 9,117 SNV alleles (3,039 positions) and 1,442 indels.
2. `bcftools csq -l` (local consequences, every transcript) with the five `chr`-prefixed Ensembl 113 GFF3 files and the panel FASTA gives, per allele and transcript: consequence, gene name, transcript and amino-acid change.
3. Scores: each value is a function of the seed `nftk-syn-vep-plugin-outputs-v1`, the allele and the field name only (sha256 → uniform number), so a variant's scores don't depend on the rest of the set. Score levels follow the most severe consequence, so they look plausible and the group-file thresholds of the legacy VEP pipeline (`vep_plugins.yaml`: CADD PHRED ≥ 28.1, REVEL ≥ 0.773, SpliceAI DS ≥ 0.2) have hits:
   - **CADD**: RawScore drawn from a range per class (LoF 5.5-9, missense/inframe 1-5.5, splice region 0.5-3, synonymous and UTR -0.5-1.5, other genic -1.5-1, intergenic -2-0.5); ClinVar P/LP records get at least 4-8.5. PHRED is a fixed monotonic piecewise-linear function of RawScore (0 at -2, 17 at 2, 26 at 4, 32 at 6, 50 at 10). RawScore has 6 decimals, PHRED 3, as in CADD.
   - **dbNSFP**: one row per SNV allele and distinct amino-acid change (`aaref`/`aaalt`, `X` = stop) over transcripts with missense, stop_gained, stop_lost or start_lost (the plugin's default consequence filter); the transcripts, their gene/protein IDs, `aapos` and `VEP_canonical` are listed `;`-separated, as in dbNSFP. Missense rows: REVEL mostly 0.03-0.65, 15% in 0.773-0.99, ClinVar P/LP 0.80-0.99; SIFT, PolyPhen-2 HDIV/HVAR, LRT, MutationTaster and AlphaMissense scores are derived from REVEL plus noise, with predictions from the usual cut-offs. Stop rows: no missense predictors (`.`), MutationTaster `A`, LRT `D`. `CADD_raw`/`CADD_phred` equal the CADD stand-in.
   - **SpliceAI**: one record per allele and overlapping named gene (gene name from Ensembl 113, which is what the plugin matches against the transcript's gene symbol). Background DS 0-0.05; splice acceptor/donor variants get DS_AL/DS_DL 0.5-0.99; splice region variants one DS of 0.2-0.7; 3% of the rest a cryptic gain (DS_AG/DS_DG 0.2-0.9). DP values -50..50. Two decimals, as in SpliceAI.
4. `bgzip`; CADD and dbNSFP `tabix -s 1 -b 2 -e 2`, SpliceAI `tabix -p vcf`. Checks: CADD has 3 rows per SNV position and one per indel; `truth.tsv` has every `syn-vep-input` record.

## Files

| File | Layout | Rows |
|---|---|---|
| `whole_genome_SNVs.tsv.gz` + `.tbi` | CADD v1.7: `## CADD GRCh38-v1.7 …` comment (the plugin requires `GRCh38` in the header), then `#Chrom Pos Ref Alt RawScore PHRED`; bare chromosome names | 9,117 |
| `gnomad.genomes.r4.0.indel.tsv.gz` + `.tbi` | same, indels in VCF representation | 1,442 |
| `dbNSFP4.9a_grch38.gz` + `.tbi` | dbNSFP 4.x column names in 4.x order, a subset: `#chr pos(1-based) ref alt aaref aaalt rs_dbSNP aapos genename Ensembl_geneid Ensembl_transcriptid Ensembl_proteinid Uniprot_acc Uniprot_entry VEP_canonical SIFT_score SIFT_pred Polyphen2_HDIV_score Polyphen2_HDIV_pred Polyphen2_HVAR_score Polyphen2_HVAR_pred LRT_score LRT_pred MutationTaster_score MutationTaster_pred REVEL_score AlphaMissense_score AlphaMissense_pred CADD_raw CADD_phred`; bare chromosome names; the file name carries `4.9a`, which the plugin parses | 1,613 (1,507 missense, 104 stop gained, 2 stop lost) |
| `dbNSFP4.9a.readme.txt` | numbered column descriptions in the dbNSFP readme style; the plugin reads column descriptions from it (without it, it warns) | |
| `spliceai_scores.raw.snv.hg38.vcf.gz` + `.tbi` | SpliceAI v1.3 VCF: the SpliceAI `##INFO` header line, bare-name contigs, `INFO/SpliceAI=ALLELE\|SYMBOL\|DS_AG\|DS_AL\|DS_DG\|DS_DL\|DP_AG\|DP_AL\|DP_DG\|DP_DL`, one record per gene | 8,292 |
| `spliceai_scores.raw.indel.hg38.vcf.gz` + `.tbi` | same, indels | 1,247 |
| `truth.tsv` | per `syn-vep-input` record: `variant_id csq_class CADD_RAW CADD_PHRED REVEL_score SpliceAI_max_DS SpliceAI_gene` and y/n flags for the three thresholds (`REVEL_score` = highest over its dbNSFP rows) | 4,527 |
| `NOTICE.txt` | the scores are fabricated | |

Threshold hits among the 4,527 records (`truth.tsv`): CADD PHRED ≥ 28.1: 314; REVEL ≥ 0.773: 103; SpliceAI DS ≥ 0.2: 248. In the VEP output (`vep_check.md`, after the plugins matched): 312, 103 and 247 (149 with DS ≥ 0.5). Size: 642 KB in total.

Chromosome names: bare (`1`, `22`) as in the real files. With the bare-name Ensembl cache and the `chr`-prefixed `syn-vep-input` VCFs, all three plugins match (checked, `vep_check.md`). The dbNSFP plugin reads its header with `tabix -h <file> 1:1008170-1082927`, which only works if chromosome `1` exists in the file under that name; it does.

## VEP check (`vep_check.md`)

VEP 113.4 (`ensemblorg/ensembl-vep:release_113.4`, digest-pinned) with the plugins bundled in that image (`/plugins`, VEP_plugins for release 113; sha256 of each `.pm` in `vep_check.md`), `--offline --everything`, `ref-vep-cache-v1`, `ref-grch38-fasta-v1`, on the `syn-vep-input-v1` VCFs, with the dbNSFP columns the legacy VEP pipeline requests. Result: CADD on 4,521 of 4,527 records with the exact stand-in value, REVEL on 435 of 435 missense records that have a REVEL row, SpliceAI on 3,971 of 3,981 records that have a row; no plugin warnings. The 6 CADD and 10 SpliceAI misses are indels in repeats: with `--hgvs` (part of `--everything`) VEP shifts them 3' and gives the plugin the shifted allele, so the match fails. With `--shift_hgvs 0` they match. The real files would behave the same.

## Caveats

- Fabricated scores: fine for testing that the pipeline runs, merges columns and applies thresholds; meaningless for anything else.
- dbNSFP is a column subset (the real 4.9a file has several hundred columns); `Uniprot_acc`, `Uniprot_entry` and `rs_dbSNP` are `.`. Because the subset's first data line in `1:1008170-1082927` doesn't exist, `transcript_match=1` (an optional plugin parameter) can't detect transcript-specific columns and stops with an error; the legacy pipeline doesn't use it.
- Amino-acid changes come from `bcftools csq`, not VEP. For the checked set every missense REVEL row matched VEP's amino-acid change.
- SpliceAI here covers all `syn-vep-input` indels; the real files cover only 1 bp insertions and 1-4 bp deletions in genes. The real CADD SNV files score every genome position; these only the dataset's SNV positions.
- The legacy `vep_plugins.yaml` names the CADD `_inclAnno` files; the score-only names used here are the ones the CADD plugin docs recommend, and the plugin reads both.
