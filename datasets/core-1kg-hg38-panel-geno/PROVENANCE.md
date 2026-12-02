# Provenance: `core-1kg-hg38-panel-geno` (CORE_1KG_HG38_PANEL_GENO, REF_1KG_HG38_PLINK)

The shared core genotype fixture: **500 unrelated 1000 Genomes 30x samples** (100 per superpopulation AFR/AMR/EAS/EUR/SAS, 50 male + 50 female each) × the **region panel** R1–R7 plus the **chr22 HapMap3 backbone**, GRCh38, `chr`-prefixed, phased. One variant set, written in every genotype format the toolkit pipelines read, plus a per-superpopulation LD reference split. BUILD_PLAN step 3; decisions D1–D3 in `docs/DECISIONS.md`.

Release: `core-1kg-hg38-panel-geno-v1`. Rebuild: `conda activate nftk-test-data && datasets/core-1kg-hg38-panel-geno/build.sh` (about 20 s once the shared 1000G subset is cached; the subset itself takes about 10 min the first time). `build.sh --verify` rebuilds into a temp dir and diffs against the committed `SHA256SUMS`.

## Files (prefix `core_1kg_hg38_panel`)

| File | What |
|---|---|
| `.pgen` / `.pvar` / `.psam` | PLINK 2 master fileset. Phased hard calls. `.psam` = `#FID IID SEX` (FID = IID = 1000G sample ID; SEX 1 = male, 2 = female). `.pvar` = `#CHROM POS ID REF ALT` (no INFO). |
| `.bed` / `.bim` / `.fam` | PLINK 1 fileset from the pgen. `.bim` col 5 = ALT, col 6 = REF. |
| `.bgen` / `.bgen.bgi` / `.sample` | BGEN v1.2, 8-bit, zlib, first allele = REF (`plink2 --export bgen-1.2 bits=8 ref-first`). Sample IDs = IID. Index made with `bgenix -index`; its Metadata row is normalised (filename = `core_1kg_hg38_panel.bgen`, times = 0) so the bytes are reproducible. `.sample`: `ID_1 ID_2 missing sex`, sex 1/2. |
| `.vcf.gz` / `.vcf.gz.tbi` | VCF 4.3, bgzipped + tabix. `FORMAT` = `GT:DS` (phased GT, DS = ALT dosage 0/1/2; `vcf-dosage=DS-force`). No INFO. For PrediXcan and tools that want dosages. |
| `.samples.tsv` | Copy of `datasets/_common/samples.tsv`: sample, population, superpopulation, sex. Use it for `--keep` by superpopulation. |
| `.superpop_ld_ref.tar.gz` | Per-superpopulation LD reference, post-GWAS layout: `{ANC}/{ANC}.chr{N}.snp.biallelic.dedup.{bed,bim,fam}` for ANC in AFR AMR EAS EUR SAS, N in 1 2 10 19 22 (75 files). SNPs only, positions with a single record (multiallelic positions dropped), polymorphic (MAC ≥ 1) in that superpopulation's 100 samples. Serves REF_1KG_HG38_PLINK in CI. |
| `.manifest.tsv` | Variant counts (also committed as `manifest.tsv`). |
| `SHA256SUMS` | Checksums of every asset above. |

## Contents (v1)

- **135,665 variants × 500 samples**: 115,570 SNVs, 20,095 indels; 3,976 positions with more than one record (multiallelic sites, kept split as biallelic records, as in the source).
- **Regions (R1–R7): 95,005 variants**: R1 9,040; R2 17,306; R3 16,677; R4 10,450; R5 20,558; R6 10,452; R7 10,522. SNVs and indels with minor allele count ≥ 3 in the 500 samples.
- **chr22 backbone: 40,660 SNPs** (outside R6/R7): HapMap 3.3 SNPs whose chr:pos:REF:ALT matches the 1000G record, MAF ≥ 0.01 in the 500 samples.
- Per chromosome: chr1 9,040; chr2 17,306; chr10 16,677; chr19 31,008; chr22 61,634.
- **Variant IDs: `chr<N>:<POS>:<REF>:<ALT>`** (e.g. `chr19:44908684:T:C`), the same in every format. No rsIDs (the backbone rsIDs are in `datasets/_common/backbone_chr22_hm3.bed`, by position).
- Per-superpopulation LD reference SNP counts: AFR 97,078; AMR 89,129; EAS 63,083; EUR 73,730; SAS 73,537.
- Key variants present (ID, ALT count of 1,000): PCSK9 R46L `chr1:55039974:G:T` (5), C679X `chr1:55063542:C:A` (4); TCF7L2 rs7903146 `chr10:112998590:C:T` (223); APOE rs429358 `chr19:44908684:T:C` (129), rs7412 `chr19:44908822:C:T` (62); APOL1 G1 `chr22:36265860:A:G`, `chr22:36265988:T:G` (56 each), G2 deletion `chr22:36265995:AATAATT:A` (31); PNPLA3 I148M `chr22:43928847:C:G` (307). PCSK9 Y142X (`chr1:55046549:C:G`, AC 1) is **not** included (MAC < 3).
- Size: 83 MB for all release assets (budget ≤ 100 MB).

## Sources

| Source | URL | Version | Licence | Used for |
|---|---|---|---|---|
| 1000 Genomes 30x phased panel (NYGC), via the shared subset `datasets/_common/cache/1kg_panel/1kGP_30x_panel500.vcf.gz` (`datasets/_common/fetch_1kg_panel.sh`, manifest `datasets/_common/1kg_panel.manifest.tsv`) | `http://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20220422_3202_phased_SNV_INDEL_SV/1kGP_high_coverage_Illumina.chr{N}.filtered.SNV_INDEL_SV_phased_panel.vcf.gz` | 20220422 phased release | IGSR: open, no embargo, redistribution allowed | all genotypes |
| Sample list | `datasets/_common/samples.tsv` (see `datasets/_common/PROVENANCE.md`) | `nftk-panel-v1` | IGSR open | samples, sex, superpopulation |
| HapMap 3.3 hg38 (Broad GATK bundle) | `https://storage.googleapis.com/gcp-public-data--broad-references/hg38/v0/hapmap_3.3.hg38.vcf.gz` (remote tabix, chr22) | file dated 2019-12-06 | HapMap: public, no restrictions | backbone allele match |

**Why redistribution is allowed:** the 1000 Genomes / IGSR data are open-access with no embargo and may be redistributed (IGSR data use statement). HapMap data are public. Only genotypes of the public 1000G samples and public variant positions are in the release. Nothing is derived from PMBB.

## Steps (`build.sh`)

1. Inputs: the shared 1000G subset (built by `_common/fetch_1kg_panel.sh` if missing; 214,179 records, 500 samples in `samples.tsv` order, INFO = CM + AC/AN/AF on the 500), and the HapMap 3.3 chr22 slice (`bcftools view -r chr22` on the remote file, cached in `_common/cache/panel/`). The script checks that the subset's sample order equals `samples.tsv`.
2. Regions R1–R7 (`bcftools view -R regions --regions-overlap pos`): drop symbolic SVs (`-e 'ALT~"<"'`, 236 records), keep minor allele count ≥ 3 (`--min-ac 3:minor`).
3. Backbone (`-r chr22 -T ^regions`): SNPs with MAF ≥ 0.01 (`-q 0.01:minor`) whose `chr:pos:REF:ALT` is a biallelic PASS HapMap 3.3 SNP.
4. Both parts: remove INFO, set ID to `%CHROM:%POS:%REF:%FIRST_ALT`; `bcftools concat -a`.
5. `plink2 --bcf … --double-id --update-sex` (sex from `samples.tsv`) `--make-pgen`; then from the pgen: `--make-bed`; `--export bgen-1.2 bits=8 ref-first id-paste=iid` + `bgenix -index` + Metadata normalisation (python `sqlite3`, `VACUUM`); `--export vcf vcf-dosage=DS-force id-paste=iid`, the `##fileDate` line removed, `bgzip` + `tabix`. All plink2 calls use `--threads 1 --output-chr chrM`.
6. Per-superpopulation LD reference: for each superpopulation and chromosome, `plink2 --keep <100 samples> --chr <N> --snps-only just-acgt --max-alleles 2 --exclude <IDs at positions with > 1 record> --mac 1 --make-bed`; packed with `tar --sort=name --mtime=@0 --owner=0 --group=0 --numeric-owner --format=gnu | bgzip`.
7. `manifest.tsv` (counts + content hashes of the `.pvar` and the decompressed VCF) and `SHA256SUMS`.

**Determinism:** no random steps. All outputs are byte-identical across rebuilds with the same tool versions (checked 2026-12-02 with `--verify`: plink2 v2.0.0-b.1.4, PLINK 1.9 not used, bcftools/htslib 1.25, bgenix 1.1.7). A different plink2, zlib or SQLite version may change the bytes of `.bgen`, `.bgi`, `.vcf.gz` or the tarball but not the content; `manifest.tsv` records content hashes for that case.

## Not included (and why)

- Symbolic SVs (`<DEL>`, `<DUP>`, `<INS>`, `<INV>`, …): PLINK/BGEN can't represent them usefully and no pipeline main path needs them.
- Region variants with minor allele count 1–2 (75,286 records) and backbone SNPs with MAF < 1%: dropped to meet the 100 MB budget (all formats including the split). See D3.
- Per-chromosome files of the all-sample fileset: `plink2 --pfile core_1kg_hg38_panel --chr 22 --make-pgen --out <prefix>.chr22` makes one in seconds.
- INFO fields (AF etc.): they would be wrong after any sample subset; compute with `plink2 --freq`.
