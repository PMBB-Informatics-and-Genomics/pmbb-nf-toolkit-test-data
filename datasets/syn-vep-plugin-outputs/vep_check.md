# VEP plugin check: `syn-vep-plugin-outputs` with VEP 113 + CADD, dbNSFP, SpliceAI

Written by `build.sh --check` (scripts/plugin_check.py). Do not edit by hand.

- Image: `ensemblorg/ensembl-vep:release_113.4@sha256:d46fbc66e5ee1c90184d0ea7c692c76984bd9a0c7607ae83d5f3cbdfcc95767a`; plugins: the VEP_plugins copies bundled in the image (`/plugins`, VEP_plugins for release 113):
  - `CADD.pm` sha256 `3f19f48ec17f140fd8e4a090cc27f507578e9e5b0af6c654d52995417906c8ac`
  - `dbNSFP.pm` sha256 `7434781c9188dc529eb3103e88fba680406955631bc9ffb5088169aab88b8667`
  - `SpliceAI.pm` sha256 `500a534c403bcbcc15753718768f0a1f352cc6b93f9119e5eba25745f7205b9a`
- Cache / FASTA: `ref-vep-cache-v1`, `ref-grch38-fasta-v1` (chr-prefixed input, bare-name cache and bare-name plugin files)
- Input: the five `syn-vep-input-v1` `chromosome_<N>.info.vcf.gz` files, concatenated
- Plugins: `--plugin CADD,snv=whole_genome_SNVs.tsv.gz,indels=gnomad.genomes.r4.0.indel.tsv.gz` `--plugin dbNSFP,dbNSFP4.9a_grch38.gz,Ensembl_transcriptid,Uniprot_acc,VEP_canonical,LRT_pred,SIFT_pred,MutationTaster_pred,Polyphen2_HDIV_pred,Polyphen2_HVAR_pred,REVEL_score` `--plugin SpliceAI,snv=spliceai_scores.raw.snv.hg38.vcf.gz,indel=spliceai_scores.raw.indel.hg38.vcf.gz` (+ `--everything --offline`)

| Field | Records with a value |
|---|---|
| CADD_PHRED | 4,521 |
| CADD_RAW | 4,521 |
| Ensembl_transcriptid | 493 |
| Uniprot_acc | 0 |
| VEP_canonical | 443 |
| LRT_pred | 493 |
| SIFT_pred | 435 |
| MutationTaster_pred | 493 |
| Polyphen2_HDIV_pred | 435 |
| Polyphen2_HVAR_pred | 435 |
| REVEL_score | 435 |
| SpliceAI_pred | 3,971 |

| Measure | Value |
|---|---|
| input records | 4,527 |
| records whose CADD_PHRED equals the value in truth.tsv | 4,521 |
| missense records with REVEL_score filled / with a dbNSFP REVEL row | 435 / 435 |
| records with SpliceAI_pred filled / with a SpliceAI row | 3,971 / 3,981 |
| records with CADD_PHRED >= 28.1 | 312 |
| records with REVEL_score >= 0.773 | 103 |
| records with SpliceAI max DS >= 0.2 / >= 0.5 | 247 / 149 |
| VEP warnings (mentioning a plugin) | 0 (0) |

Records without the CADD value (`chr1_55007200_A_AGGCTGCC`, `chr2_20667362_G_GGGCGGC`, `chr2_20667362_G_GGGCGGCGGC`, `chr2_20667362_G_GGGCGGCGGCGGC`, `chr2_20667362_G_GGGCGGCGGCGGCGGCGGC`, `chr2_20667362_G_GGGCGGCGGCGGCGGCGGCGGC`): indels in repeats. With `--hgvs` (part of `--everything`) VEP shifts them 3' on overlapping transcripts and hands the plugin the shifted allele, so its allele match fails. With `--shift_hgvs 0` they get their CADD value (checked by hand on two of them). The real CADD files behave the same.

Records with a SpliceAI row but no SpliceAI_pred: indels shifted 3' by VEP on overlapping transcripts (same cause as the CADD misses above). REVEL rows are matched by amino-acid change (`pep_match`), so a dbNSFP row whose change comes from a transcript VEP calls differently would stay empty.

| Check | Result |
|---|---|
| CADD on every SNV and >= 99% of all records, with the truth.tsv value | PASS |
| no requested dbNSFP field reported as invalid_field | PASS |
| REVEL_score filled for >= 99% of missense records with a dbNSFP row | PASS |
| SpliceAI_pred filled for >= 99% of records with a SpliceAI row | PASS |
| hits for CADD >= 28.1, REVEL >= 0.773, SpliceAI >= 0.2 and >= 0.5 | PASS |
| no plugin warnings | PASS |

**Result: all checks passed.**
