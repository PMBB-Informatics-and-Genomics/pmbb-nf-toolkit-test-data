# VEP check: `syn-vep-input` with VEP 113 --offline --everything

Written by `build.sh --check` (scripts/vep_check.py). Do not edit by hand.

- Image: `ensemblorg/ensembl-vep:release_113.4@sha256:d46fbc66e5ee1c90184d0ea7c692c76984bd9a0c7607ae83d5f3cbdfcc95767a`
- Command: `vep --offline --cache --dir_cache <cache> --species homo_sapiens --assembly GRCh38 --cache_version 113 --everything --fork 4 --no_stats --tab --fasta <fasta>`
- Cache: `ref_vep_cache_113_GRCh38_panel.tar.gz` (release `ref-vep-cache-v1`); FASTA: `ref_grch38_panel.fa.gz` (release `ref-grch38-fasta-v1`)
- Input: the five `chromosome_<N>.info.vcf.gz` files concatenated; REF alleles checked against the FASTA first (`bcftools norm -c e`: no mismatch)

| Measure | Value |
|---|---|
| input records | 4,527 |
| records in VEP output | 4,527 |
| output rows | 33,807 |
| records with >= 1 transcript row | 4,385 |
| records with only `intergenic_variant` | 136 |
| records with a coding or splice-site consequence (any transcript) | 944 |
| records with a LoF consequence (stop_gained, frameshift, splice acceptor/donor, start_lost) | 215 |
| VEP warnings | 0 |

## Records per consequence term (record counted once per term, any transcript)

| Term | Records | On MANE Select |
|---|---|---|
| missense_variant | 434 | 388 |
| synonymous_variant | 271 | 256 |
| stop_gained | 60 | 55 |
| frameshift_variant | 102 | 97 |
| splice_acceptor_variant | 22 | 20 |
| splice_donor_variant | 29 | 27 |
| splice_region_variant | 63 | 51 |
| inframe_insertion | 14 | 14 |
| inframe_deletion | 22 | 18 |
| start_lost | 2 | 1 |
| stop_lost | 0 | 0 |
| intron_variant | 2,431 | 1,409 |
| 3_prime_UTR_variant | 1,437 | 1,060 |
| 5_prime_UTR_variant | 320 | 151 |
| upstream_gene_variant | 1,432 | 340 |
| downstream_gene_variant | 2,126 | 446 |
| intergenic_variant | 142 | 0 |
| non_coding_transcript_variant | 1,420 | 0 |
| NMD_transcript_variant | 942 | 0 |
| non_coding_transcript_exon_variant | 741 | 0 |
| regulatory_region_variant | 474 | 0 |
| splice_polypyrimidine_tract_variant | 103 | 89 |
| splice_donor_region_variant | 14 | 11 |
| splice_donor_5th_base_variant | 7 | 5 |
| coding_sequence_variant | 3 | 2 |
| mature_miRNA_variant | 1 | 0 |
| stop_retained_variant | 1 | 0 |

## By selection class (`variants.tsv`)

| Source | Class | Type | Records | With transcript row | Coding/splice-site | LoF | Missense |
|---|---|---|---|---|---|---|---|
| 1000G | clinvar | indel | 2 | 2 | 2 | 2 | 0 |
| 1000G | clinvar | snv | 2 | 2 | 2 | 0 | 2 |
| 1000G | exonic | indel | 469 | 469 | 33 | 14 | 0 |
| 1000G | exonic | snv | 2,100 | 2,100 | 643 | 14 | 376 |
| 1000G | multi | indel | 664 | 633 | 13 | 0 | 0 |
| 1000G | multi | snv | 136 | 124 | 8 | 0 | 3 |
| 1000G | nonexonic | indel | 210 | 193 | 0 | 0 | 0 |
| 1000G | nonexonic | snv | 700 | 618 | 1 | 0 | 1 |
| ClinVar | clinvar | indel | 97 | 97 | 97 | 93 | 0 |
| ClinVar | clinvar | snv | 147 | 147 | 145 | 92 | 52 |

| Check | Result |
|---|---|
| every input record in the output | PASS |
| every record has a transcript row or is intergenic (inside the cache bins) | PASS |
| missense_variant present | PASS |
| stop_gained present | PASS |
| frameshift_variant present | PASS |
| splice_acceptor/donor present | PASS |
| synonymous_variant present | PASS |

**Result: all checks passed.**
