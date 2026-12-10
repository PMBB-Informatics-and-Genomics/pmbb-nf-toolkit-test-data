# Provenance: `syn-vep-input` (SYN_VEP_INPUT_VCF)

Public sites-only VCFs for the VEP pipeline's test input, replacing the legacy test VCFs (which are PMBB variant sites). 4,527 records in regions R1-R7: a seeded, per-region sample of 1000 Genomes 30x sites enriched for coding variants, plus ClinVar pathogenic / likely pathogenic records. Only R1-R7, because `ref-vep-cache-v1` and `ref-grch38-fasta-v1` cover only those regions. Decision D31 in `docs/DECISIONS.md`.

Release: `syn-vep-input-v1`. Rebuild: `conda run --no-capture-output -n nftk-test-data datasets/syn-vep-input/build.sh` (about 10 s once the inputs are cached). `--verify` rebuilds into a temp dir and diffs against `SHA256SUMS` (byte-identical rebuild checked 2026-12-09). `--check` runs VEP 113 on the output and writes `vep_check.md`. Built 2026-12-09.

## Sources

| What | Value |
|---|---|
| Variant sites | 1000 Genomes 30x high-coverage phased panel (NYGC, GRCh38, IGSR 2022-04-22), via the shared 500-sample subset `datasets/_common/cache/1kg_panel/1kGP_30x_panel500.vcf.gz` (built by `datasets/_common/fetch_1kg_panel.sh`; `build.sh` runs it if the cache is missing). Same samples and sites as the core genotype fixture `core-1kg-hg38-panel-geno-v1`. Licence: IGSR, open (no restrictions; cite the 1000 Genomes Project). |
| ClinVar | `https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/archive_2.0/2026/clinvar_20261122.vcf.gz` (release 2026-11-22, the same release the panel checks used), read with remote tabix. Records with `CLNSIG` containing `Pathogenic` or `Likely_pathogenic` (this includes `Pathogenic/Likely_pathogenic` and P/LP with risk-factor or similar extra terms; not `Conflicting_classifications_of_pathogenicity`), POS in R1-R7: 3,604 records. The extracted table is sha256-pinned in `build.sh`. Licence: NCBI, public domain. |
| Exons | Ensembl 113 GTF `https://ftp.ensembl.org/pub/release-113/gtf/homo_sapiens/Homo_sapiens.GRCh38.113.gtf.gz` (sha256 `62f1709b…c466`, pinned in `build.sh`; shared cache `datasets/_common/cache/panel/`). Licence: Ensembl, no restrictions. |
| Panel | `datasets/_common/regions.bed` (R1-R7). The chr22 HapMap3 backbone is not used (the VEP cache slice has no bins there). |
| Tools | bcftools / htslib 1.25, bedtools, Python 3.12 (stdlib only). |

**Why redistribution is allowed:** the files hold only chromosome, position, REF/ALT and an ID made from them, for public 1000 Genomes sites (open) and ClinVar records (public domain). No genotypes, no allele counts, no INFO. Nothing is derived from PMBB data: the legacy PMBB-derived VCFs were not read or used.

## Steps (`build.sh`, `scripts/select_variants.py`; Python run with `-I`)

1. Exon BED: every `exon` row of a transcript with `transcript_biotype "protein_coding"` in the Ensembl 113 GTF, widened by 50 bp on each side, `chr`-prefixed, merged with `bedtools merge`, cut to R1-R7 (1,478 intervals, 730 kb).
2. 1000G records: `bcftools view -G -R regions --regions-overlap pos -e 'ALT~"<"' -c1` on the shared subset, so POS is in R1-R7, no symbolic ALTs (SVs) and AC > 0 in the 500 samples. Multiallelic sites are already split into one record per ALT there.
3. Each 1000G position gets one class, the first that applies:
   - `clinvar`: a record at the position matches a ClinVar P/LP record exactly (chrom, pos, ref, alt). All are kept.
   - `multi`: more than one record at the position (a multiallelic site).
   - `exonic` / `nonexonic` + `snv` / `indel`: the single record's REF span overlaps the exon BED or not; `snv` when REF and ALT are both 1 bp, otherwise `indel`.
4. Seeded sample per region and class (`random.Random("nftk-syn-vep-input-v1:<region>:<class>")`, `min(target, available)` positions), keeping every 1000G record at a chosen position. Targets per region: 300 exonic SNV, 80 exonic indel, 100 non-exonic SNV, 30 non-exonic indel, 40 multiallelic positions (up to 20 overlapping an exon, the rest non-exonic).
5. ClinVar-only records: only 4 ClinVar P/LP records are in the 1000G subset, so up to 40 P/LP records per region that are not in 1000G are added (seeded sample; REF and ALT at most 50 bp and A/C/G/T only). Their class is `clinvar` and source `ClinVar`.
6. One sites-only VCF per chromosome (`##fileformat`, one `##contig` line with the GRCh38 length, a `##source` line, no INFO/FORMAT definitions); QUAL, FILTER and INFO are `.`; ID `chr<N>_<POS>_<REF>_<ALT>` (the legacy VEP input style); sorted by position, REF, ALT; `bgzip`, `tabix -p vcf`.
7. Checks: the VCF records equal the `variants.tsv` rows, no record is outside R1-R7, IDs are unique. `--check` also checks every REF against `ref_grch38_panel.fa.gz` (`bcftools norm -c e`: no mismatch).

## Files

| File | What |
|---|---|
| `chromosome_{1,2,10,19,22}.info.vcf.gz` + `.tbi` | Sites-only VCFs. Pipeline params (legacy layout): `input_prefix = 'chromosome_'`, `input_suffix = '.info.vcf.gz'`. |
| `chromosome_list.txt` | `chunks_file`: `1 2 10 19 22`, one per line. |
| `batches.tsv` | `batches_file`: `<batch>\t<chunk>`, one batch per chromosome (`1\t1`, …). The legacy pipeline reads the batch name from column 1 and the chunk from column 2. |
| `variants.tsv` | One row per record: `variant_id chrom pos ref alt region source class type in_exon50 clinvar_plp clinvar_id n_records_at_pos`. `source` is `1000G` or `ClinVar`; `class` is `clinvar`, `exonic`, `nonexonic` or `multi`; `type` is `snv` or `indel`; `clinvar_id` is the ClinVar VariationID for P/LP records. For tests that assert coverage. |
| `summary.tsv` | Per region: positions chosen per class, records, SNV / indel records, multiallelic positions, ClinVar P/LP records, and the size of each pool sampled from. |

## Contents (from `summary.tsv`)

| Region | Records | SNV | Indel | Exonic SNV pos | Exonic indel pos | Non-exonic SNV pos | Non-exonic indel pos | Multiallelic pos | ClinVar P/LP records |
|---|---|---|---|---|---|---|---|---|---|
| R1 PCSK9 | 626 | 443 | 183 | 300 | 36 (all) | 100 | 30 | 44 | 40 |
| R2 APOB | 634 | 447 | 187 | 300 | 53 (all) | 100 | 30 | 40 | 41 |
| R3 TCF7L2 | 663 | 442 | 221 | 300 | 80 | 100 | 30 | 40 | 40 |
| R4 LDLR | 663 | 446 | 217 | 300 | 80 | 100 | 30 | 40 | 41 |
| R5 APOE | 667 | 437 | 230 | 300 | 80 | 100 | 30 | 40 | 41 |
| R6 APOL1 | 670 | 440 | 230 | 300 | 80 | 100 | 30 | 43 | 40 |
| R7 PNPLA3 | 604 | 430 | 174 | 300 | 60 (all) | 100 | 30 | 40 | 5 (all P/LP in R7) |
| **Total** | **4,527** | **3,085** | **1,442** | 2,100 | 469 | 700 | 210 | 287 | 248 (4 in 1000G, 244 ClinVar-only) |

Multiallelic positions above count every position with more than one record, including the few where a ClinVar-only record lands on a sampled 1000G position. Size: 369 KB in total (the five VCFs are 39 KB). VEP 113 (`vep_check.md`): every record annotated, 434 missense, 271 synonymous, 60 stop_gained, 102 frameshift, 22 splice acceptor, 29 splice donor, 63 splice region records; 136 records are intergenic only (inside the cache bins).

## Use

- VEP pipeline CI: point `input_directory` at the downloaded assets, with `input_prefix`, `input_suffix`, `chunks_file`, `batches_file` as above, and the VEP cache / FASTA params at `ref-vep-cache-v1` / `ref-grch38-fasta-v1`.
- Plugin data for these variants (CADD, dbNSFP, SpliceAI stand-ins): `syn-vep-plugin-outputs-v1`.
- The 1000G records are a subset of the core genotype fixture's sites (`core-1kg-hg38-panel-geno-v1` keeps MAC >= 3 records, so very rare ones here are not in its genotypes). VEP group files made from this input chain to SAIGE on the core fixture through the variant positions; the IDs here use the legacy `chr<N>_<POS>_<REF>_<ALT>` form, the core fixture uses `chrN:pos:ref:alt`.

## Caveats

- Sites are chosen by class, not by frequency: common and rare variants are mixed. ClinVar-only records have no 1000G genotypes.
- "Exonic" means within 50 bp of an exon of any protein-coding transcript, so it includes UTRs and splice regions; about a third of exonic SNVs are coding (see `vep_check.md`).
- Only 1000G records with an exact ClinVar P/LP match count as `clinvar` in 1000G; other alleles at a P/LP position are sampled like any other position.
