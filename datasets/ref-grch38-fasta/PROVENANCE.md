# Provenance: `ref-grch38-fasta` (REF_GRCH38_FASTA)

GRCh38 reference sequence for the region panel: the **Ensembl release 113 primary-assembly sequence of chr1, chr2, chr10, chr19 and chr22**, `chr`-prefixed, as **full-length contigs** in which every base outside the panel is `N`. Kept (real) sequence: regions R1–R5 from `datasets/_common/regions.bed`, and the **whole of chr22** (R6, R7 and the HapMap3 backbone, which is spread over the chromosome). BUILD_PLAN step 6; decision in `docs/DECISIONS.md`.

Release: `ref-grch38-fasta-v1`. Rebuild: `conda activate nftk-test-data && datasets/ref-grch38-fasta/build.sh` (about 1 min once the sources are cached; the first run downloads about 210 MB). `build.sh --verify` rebuilds into a temp dir and diffs against the committed `SHA256SUMS`.

## Files (prefix `ref_grch38_panel`)

| File | What |
|---|---|
| `.fa.gz` | bgzipped FASTA, 60 bases per line, upper case. Contigs in karyotypic order: `chr1`, `chr2`, `chr10`, `chr19`, `chr22`, with their real GRCh38 lengths. Headers are just `>chrN`. |
| `.fa.gz.fai` / `.fa.gz.gzi` | `samtools faidx` indexes (both are needed for random access to the bgzipped file, e.g. by VEP `--fasta`, `bcftools norm -f`, `samtools faidx`). |
| `.unmasked.bed` | The intervals that carry real sequence (0-based BED): R1–R5 and `chr22 0 50818468`. |
| `.manifest.tsv` | Per contig: length, unmasked bp, non-N bp, md5 of the (upper-case) sequence; content sha256 of the decompressed FASTA. Also committed as `manifest.tsv`. |
| `SHA256SUMS` | Checksums of every asset above. |

## Contents (v1)

| Contig | Length | Real sequence kept | Non-N bases |
|---|---|---|---|
| chr1 | 248,956,422 | R1 55,000,001-56,000,000 | 1,000,000 |
| chr2 | 242,193,529 | R2 20,000,001-22,000,000 | 1,999,999 |
| chr10 | 133,797,422 | R3 112,000,001-114,000,000 | 2,000,000 |
| chr19 | 58,617,616 | R4 11,000,001-12,000,000; R5 44,000,001-46,000,000 | 3,000,000 |
| chr22 | 50,818,468 | whole chromosome | 39,159,777 |

- Size: **15.2 MB** for all release assets (`.fa.gz` 15.0 MB).
- Checks run by `build.sh`: contig lengths equal the Ensembl source; every `regions.bed` interval is unmasked; every base outside the kept intervals is `N`.
- Checked once on 2026-12-02 (not part of `build.sh`, because it needs the genotype fixture): `bcftools norm -f ref_grch38_panel.fa.gz --check-ref e` passes on all **135,665** records of `core-1kg-hg38-panel-geno-v1` and on all 213,943 non-symbolic records of the shared 1000G panel subset (0 REF mismatches); all **57,340** `ref-hapmap3-b38-v1` REF alleles match. Spot checks: `chr19:44908684` = T (APOE rs429358), `chr22:36265995-36266001` = AATAATT (APOL1 G2), `chr10:112998590` = C (TCF7L2 rs7903146).

## Sources

| Source | URL | Version | Licence | Used for |
|---|---|---|---|---|
| Ensembl GRCh38 unmasked chromosome FASTA (`dna`, not `dna_sm`/`dna_rm`) | `https://ftp.ensembl.org/pub/release-113/fasta/homo_sapiens/dna/Homo_sapiens.GRCh38.dna.chromosome.{1,2,10,19,22}.fa.gz` | Ensembl release 113 (GRCh38.p14 primary assembly). sha256 pinned in `build.sh`; the BSD `sum` values match Ensembl's `CHECKSUMS` file | Ensembl: data free to use and redistribute without restriction. The GRCh38 sequence itself is from the Genome Reference Consortium / INSDC, which places no restrictions on use | all sequence |
| Region panel | `datasets/_common/regions.bed` (see `datasets/_common/PROVENANCE.md`) | `nftk-panel-v1` | ours | which intervals to keep |

Downloads are cached in `datasets/_common/cache/ref_fasta/` and checked against the pinned sha256 on every run.

**Why redistribution is allowed:** the reference genome sequence is public (GRC/INSDC) and Ensembl releases its data with no restrictions on use or redistribution. Nothing here is derived from PMBB.

## Steps (`build.sh`)

1. Fetch the five Ensembl 113 chromosome files (if not cached) and check their sha256.
2. For each chromosome: decompress, rename the header `>22 dna:chromosome chromosome:GRCh38:22:1:50818468:1 REF` to `>chr22`, index with `samtools faidx`.
3. Kept intervals: the `regions.bed` rows for that chromosome (chr1, chr2, chr10, chr19), or the whole chromosome (chr22). `bedtools complement` gives the masked intervals; `bedtools maskfasta` writes `N` there (line width stays 60).
4. Concatenate in karyotypic order, `bgzip`, `samtools faidx` (writes `.fai` and `.gzi`).
5. Checks (above), `manifest.tsv`, `SHA256SUMS`.

**Determinism:** no random steps; byte-identical across rebuilds with the same tool versions (checked 2026-12-02 with `--verify`: samtools/htslib 1.25, bedtools 2.31.1). A different htslib/zlib/libdeflate may change the bgzip bytes but not the content; `manifest.tsv` records the content sha256 and per-contig md5 for that case.

## Using it

- Chromosome names are `chr`-prefixed, matching every other panel dataset. VEP 113 looks up FASTA sequences with and without the `chr` prefix (`Bio::EnsEMBL::Variation::Utils::FastaSequence`), so the same file works with an Ensembl (bare-name) VEP cache and a `chr`-prefixed VCF. Pipelines that hard-code `Homo_sapiens_assembly38_nochr.fasta` should point `--fasta` at this file instead.
- Only variants inside the panel (R1–R7) or on chr22 have real flanking sequence. Anything else sits in `N` and will fail a REF check, which is the intended signal that a test input is outside the panel.

## Not included (and why)

- Other chromosomes, alt/decoy/HLA contigs, chrM: no panel data there. A tool that insists on a full-genome sequence dictionary would need the real reference.
- Soft-masked (`dna_sm`) sequence: VEP and bcftools don't need it; all upper case keeps the bytes simple.
- A Picard `.dict`: no pipeline in `inventory/usage.csv` uses GATK/Picard. `samtools dict ref_grch38_panel.fa.gz` makes one if needed.
