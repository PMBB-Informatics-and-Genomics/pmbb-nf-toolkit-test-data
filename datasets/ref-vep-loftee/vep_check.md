# VEP 113 + LOFTEE check: `ref-vep-loftee`

Written by `check_vep.sh` (not part of the release). VEP run offline in docker.

- VEP image: `ensemblorg/ensembl-vep:release_113.4@sha256:d46fbc66e5ee1c90184d0ea7c692c76984bd9a0c7607ae83d5f3cbdfcc95767a`
- LOFTEE commit: `a46b502a68c812c8ae0c5a5721c0603fe81cae8d` (grch38 branch), loaded from the release's plugin tarball
- Annotation source: panel VEP cache (ref_vep_cache_113_GRCh38_panel.tar.gz); FASTA: panel GRCh38 FASTA (`ref-grch38-fasta`)
- Input: core genotype fixture variants (`core-1kg-hg38-panel-geno`, chr-prefixed) within 10 bp of a protein-coding CDS in R1-R7

| Measure | Value |
|---|---|
| input variants | 1634 |
| variants in output | 1634 |
| output rows (variant x feature) | 13456 |
| rows with a LoF call | 62 (HC 51, LC 11) |
| variants with a LoF call | 28 |
| LoF rows with GERP_DIST / non-zero | 46 / 41 |
| transcript-level SNV rows with an ancestral allele | 12701 of 12933 |
| LoF_filter counts | ANC_ALLELE 1, END_TRUNC 10 |
| LoF_flags counts | NON_CAN_SPLICE 1, PHYLOCSF_UNLIKELY_ORF 5, PHYLOCSF_WEAK 1 |
| LoF_info keys | 50_BP_RULE 46, ANN_ORF 46, BP_DIST 46, DIST_FROM_LAST_EXON 46, GERP_DIST 46, INTRON_SIZE 16, MAX_ORF 46, PERCENTILE 46 |

| Check | Result |
|---|---|
| every input variant annotated | PASS |
| transcript-level rows present | PASS |
| LOFTEE HC calls present | PASS |
| LOFTEE LC calls present | PASS |
| GERP bigWig read (GERP_DIST != 0) | PASS |
| PhyloCSF db read (ANN_ORF present) | PASS |
| ancestral FASTA read (ancestral allele found) | PASS |
