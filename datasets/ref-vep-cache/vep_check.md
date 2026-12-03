# VEP check: `ref-vep-cache` with VEP 113 --offline

Written by `build.sh --check` (scripts/vep_check.py). Do not edit by hand.

- Image: `ensemblorg/ensembl-vep:release_113.4@sha256:d46fbc66e5ee1c90184d0ea7c692c76984bd9a0c7607ae83d5f3cbdfcc95767a`
- Command: `vep --offline --cache --dir_cache <cache> --species homo_sapiens --assembly GRCh38 --cache_version 113 --everything --fork 4 --no_stats --tab --fasta <fasta>`
- FASTA: `ref_grch38_panel.fa.gz (ref-grch38-fasta)`
- Input: sites of `core_1kg_hg38_panel.vcf.gz` (release `core-1kg-hg38-panel-geno-v1`) inside regions R1-R7
- Variants in: 95,005; variants out: 95,005; output rows: 585,453; rows on Ensembl transcripts: 568,779; variants with ≥ 1 transcript row: 85,408

## Key variants (MANE Select transcript)

| Variant | ID | Transcript | Consequence | HGVSp | rsID | gnomADg_AF | CLIN_SIG |
|---|---|---|---|---|---|---|---|
| PCSK9 R46L | `chr1:55039974:G:T` | ENST00000302118 (NM_174936.4) | missense_variant | ENSP00000303208.5:p.Arg46Leu | rs11591147 | 0.01224 | association,benign/likely_benign,pathogenic,benign |
| PCSK9 C679X | `chr1:55063542:C:A` | ENST00000302118 (NM_174936.4) | stop_gained | ENSP00000303208.5:p.Cys679Ter | rs28362286 | 0.002356 | pathogenic,association,conflicting_interpretations_of_pathogenicity,benign |
| TCF7L2 rs7903146 | `chr10:112998590:C:T` | ENST00000355995 (NM_001367943.1) | intron_variant | - | rs7903146 | 0.274 | risk_factor |
| APOE rs429358 | `chr19:44908684:T:C` | ENST00000252486 (NM_000041.4) | missense_variant | ENSP00000252486.3:p.Cys130Arg | rs429358 | 0.1574 | pathogenic/established_risk_allele,association,drug_response,pathogenic,likely_pathogenic,uncertain_significance,conflicting_interpretations_of_pathogenicity,risk_factor |
| APOE rs7412 | `chr19:44908822:C:T` | ENST00000252486 (NM_000041.4) | missense_variant | ENSP00000252486.3:p.Arg176Cys | rs7412 | 0.07784 | benign,likely_benign,pathogenic,drug_response |
| APOL1 G1 (S342G) | `chr22:36265860:A:G` | ENST00000397278 (NM_003661.4) | missense_variant | ENSP00000380448.4:p.Ser342Gly | rs73885319 | 0.0624 | established_risk_allele,pathogenic,likely_risk_allele,risk_factor,uncertain_significance |
| APOL1 G1 (I384M) | `chr22:36265988:T:G` | ENST00000397278 (NM_003661.4) | missense_variant | ENSP00000380448.4:p.Ile384Met | rs60910145 | 0.06177 | uncertain_significance,risk_factor,pathogenic,established_risk_allele,benign |
| APOL1 G2 | `chr22:36265995:AATAATT:A` | ENST00000397278 (NM_003661.4) | inframe_deletion | ENSP00000380448.4:p.Asn388_Tyr389del | rs71785313 | 0.03881 | uncertain_significance,pathogenic,risk_factor,likely_risk_allele |
| PNPLA3 I148M | `chr22:43928847:C:G` | ENST00000216180 (NM_025225.3) | missense_variant | ENSP00000216180.3:p.Ile148Met | rs738409 | 0.2281 | benign,conflicting_interpretations_of_pathogenicity |

## Rows with a value, per column

| Column | Rows |
|---|---|
| Consequence | 585,453 |
| IMPACT | 585,453 |
| SYMBOL | 470,137 |
| Gene | 568,779 |
| Feature | 575,856 |
| BIOTYPE | 575,856 |
| CANONICAL | 117,340 |
| MANE_SELECT | 58,129 |
| SIFT | 2,197 |
| PolyPhen | 2,192 |
| DOMAINS | 4,470 |
| HGVSc | 382,746 |
| HGVSp | 4,683 |
| Existing_variation | 585,280 |
| AF | 483,669 |
| AFR_AF | 483,669 |
| gnomADe_AF | 97,037 |
| gnomADg_AF | 584,212 |
| MAX_AF | 584,235 |
| CLIN_SIG | 19,285 |
| SOMATIC | 0 |
| PHENO | 35,277 |
| PUBMED | 37,037 |
| MOTIF_NAME | 0 |
| TSL | 327,796 |
| APPRIS | 105,838 |
| CCDS | 155,103 |
| ENSP | 290,715 |
| SWISSPROT | 137,166 |
| UNIPARC | 285,342 |

## Consequence terms (rows containing the term)

| Term | Rows |
|---|---|
| intron_variant | 362,538 |
| non_coding_transcript_variant | 166,432 |
| downstream_gene_variant | 93,539 |
| upstream_gene_variant | 92,451 |
| NMD_transcript_variant | 21,992 |
| intergenic_variant | 9,597 |
| non_coding_transcript_exon_variant | 8,746 |
| regulatory_region_variant | 7,077 |
| 3_prime_UTR_variant | 5,365 |
| synonymous_variant | 2,305 |
| missense_variant | 2,221 |
| 5_prime_UTR_variant | 1,386 |
| splice_polypyrimidine_tract_variant | 907 |
| splice_region_variant | 682 |
| splice_donor_region_variant | 160 |
| inframe_insertion | 49 |
| inframe_deletion | 44 |
| splice_donor_5th_base_variant | 41 |
| splice_donor_variant | 36 |
| splice_acceptor_variant | 35 |
| frameshift_variant | 30 |
| stop_gained | 25 |
| stop_retained_variant | 5 |
| mature_miRNA_variant | 4 |
| start_lost | 3 |
| stop_lost | 1 |

**Result: all checks passed.**
