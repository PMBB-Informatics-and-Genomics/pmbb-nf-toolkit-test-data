# Provenance: `ref-vep-loftee` (REF_VEP_LOFTEE)

The files the VEP **LOFTEE** plugin (LoF.pm, `grch38` branch) reads, cut down to the region panel (`datasets/_common/regions.bed`, R1–R7), plus the plugin code at a pinned commit. The data come from **Ensembl release 113** (GERP, ancestral sequence, exon coordinates), not from LOFTEE's own data directory, except for the PhyloCSF scores, which are **synthetic** (see "Why the PhyloCSF scores are synthetic"). BUILD_PLAN step 9 (extended tier); decisions in `docs/DECISIONS.md`.

Release: `ref-vep-loftee-v1`. Rebuild: `conda activate nftk-test-data && datasets/ref-vep-loftee/build.sh` (about 1–2 min once the sources are cached; the first run downloads about 900 MB: the 862 MB ancestral tarball, the 62 MB GTF if not already cached, and about 80 MB of GERP bigWig range requests). `build.sh --verify` rebuilds into a temp dir and diffs against the committed `SHA256SUMS`.

## Files

File names are the ones LOFTEE's README uses, so the extracted release can stand in for a `loftee_db_GRCh38/` directory.

| File | Size | What |
|---|---|---|
| `gerp_conservation_scores.homo_sapiens.GRCh38.bw` | 62.4 MB | Ensembl 113 GERP++ scores (91 eutherian mammals), R1–R7 only. Contigs use **bare** Ensembl names (`1`, `2`, `10`, `19`, `22`) with real GRCh38 lengths, like the upstream file. |
| `human_ancestor.fa.gz` (+ `.fai`, `.gzi`) | 12.1 MB | Ensembl 113 human ancestral sequence (EPO, 10 primates). Full-length contigs for chromosomes 1, 2, 10, 19, 22, every base outside R1–R7 set to `N`. Each contig appears **twice**, as `1` and `chr1` etc., so `samtools faidx` lookups work whatever naming the VEP input or cache uses. bgzipped, indexed with `samtools faidx`. |
| `loftee.sql` | 1.35 MB | SQLite PhyloCSF database with LOFTEE's exact schema (`phylocsf_summary`, both indexes). One row per coding exon (6,530 rows, 888 transcripts, 161 genes) of every Ensembl 113 transcript with a CDS whose span overlaps R1–R7; coordinates are real, **scores are synthetic**. An extra table `nftk_provenance` says so. |
| `loftee-grch38-a46b502.tar.gz` | 1.57 MB | `git archive` of LOFTEE at commit `a46b502a68c812c8ae0c5a5721c0603fe81cae8d` (head of branch `grch38`), prefix `loftee/`. Pass `--dir_plugins <dir>/loftee` and `loftee_path:<dir>/loftee`. |
| `ref_vep_loftee.manifest.tsv` | 1 KB | Counts and content hashes (GERP bedGraph sha256, ancestral FASTA sha256, PhyloCSF SQL-dump sha256, plugin tar sha256). Also committed as `manifest.tsv`. |
| `SHA256SUMS` | | Checksums of every asset above. |

Total **75 MB** (within the 500 MB per-asset budget; extended tier, not `core`).

## Sources

| Source | URL | Version | Licence | Used for |
|---|---|---|---|---|
| Ensembl GERP conservation scores, 91 mammals (bigWig, 12.6 GB) | `https://ftp.ensembl.org/pub/release-113/compara/conservation_scores/91_mammals.gerp_conservation_score/gerp_conservation_scores.homo_sapiens.GRCh38.bw` | Ensembl 113. Read by HTTP range requests (`bigWigToBedGraph -chrom -start -end`), never downloaded whole; the result is pinned by `gerp_content_sha256` in the manifest and by `SHA256SUMS` | Ensembl: data free to use and redistribute without restriction | GERP bigWig |
| Ensembl human ancestral sequence (`homo_sapiens_ancestor_GRCh38.tar.gz`, 862 MB) | `https://ftp.ensembl.org/pub/release-113/fasta/ancestral_alleles/homo_sapiens_ancestor_GRCh38.tar.gz` | Ensembl 113 (inferred from the Ensembl Compara 106 10-primate EPO alignment, per the tarball README). BSD `sum` `03961 841974` matches Ensembl's `CHECKSUMS`; sha256 `0cf6ba15…f826` pinned in `build.sh` | Ensembl: no restrictions | ancestral FASTA |
| Ensembl GTF | `https://ftp.ensembl.org/pub/release-113/gtf/homo_sapiens/Homo_sapiens.GRCh38.113.gtf.gz` | Ensembl 113; BSD `sum` matches `CHECKSUMS`; sha256 `62f1709b…c466` pinned. Reuses the shared copy in `datasets/_common/cache/panel/` if present | Ensembl: no restrictions | exon coordinates of the PhyloCSF rows |
| LOFTEE plugin code | `https://github.com/konradjk/loftee.git`, branch `grch38` | commit `a46b502a68c812c8ae0c5a5721c0603fe81cae8d` (2022-02-24) | **Apache-2.0** (`LICENSE` in the repo; the inventory said MIT, which is wrong) | plugin tarball; schema of `loftee.sql` |
| Region panel | `datasets/_common/regions.bed` | `nftk-panel-v1` | ours | which intervals to keep |
| LOFTEE GRCh38 `loftee.sql.gz` (PhyloCSF) | `https://personal.broadinstitute.org/konradk/loftee_data/GRCh38/loftee.sql.gz` | 2022-06-21 file (30 MB) | **no licence stated** | **not published.** Used only to copy the schema and, with `--real-phylocsf`, for a local-only real slice (`DOWNLOAD.md`) |

Downloads are cached in `datasets/_common/cache/loftee/` (ancestral tarball, GERP region bedGraphs under `gerp_e113/`, bare clone `loftee.git`).

**Why redistribution is allowed:** Ensembl releases its data with no restrictions on use or redistribution; LOFTEE's code is Apache-2.0, which permits redistribution with the licence file (it is inside the tarball). The PhyloCSF scores are not redistributed. Nothing here is derived from PMBB.

## Why the PhyloCSF scores are synthetic

LOFTEE's GRCh38 `loftee.sql` is a file on the author's personal web space with no licence attached, and the repository's Apache-2.0 licence covers the code, not that file. With no licence we can't assume redistribution is allowed, so we treat it like the other non-redistributable plugin data: a synthetic stand-in in the release, real data by `DOWNLOAD.md`.

The PhyloCSF table only drives two LOFTEE **flags** (`PHYLOCSF_WEAK`, `PHYLOCSF_UNLIKELY_ORF`) and the `LoF_info` fields `ANN_ORF`, `MAX_ORF` and `PHYLOCSF_TOO_SHORT` (no row for the exon). It never changes HC/LC or `LoF_filter` (LoF.pm at the pinned commit). The stand-in keeps the real exon coordinates and sets scores from `sha256("nftk-loftee-phylocsf-v1:<transcript>:<exon>")`: the annotated frame is positive for about 85% of exons; of the rest, half have another positive frame (→ `PHYLOCSF_UNLIKELY_ORF`), half none (→ `PHYLOCSF_WEAK`). So all flag paths are exercised. Compared with the real file over the same transcripts: the real one has 5,549 rows for 783 of the 888 transcripts (transcripts it lacks, presumably newer than its annotation, give `PHYLOCSF_TOO_SHORT`); 5,381 of the 5,535 shared (transcript, exon) keys have identical coordinates.

## Steps (`build.sh`)

1. Fetch and check the GTF and the ancestral tarball (BSD sum against Ensembl `CHECKSUMS`, plus pinned sha256). For each `regions.bed` row, `bigWigToBedGraph` the region out of the remote GERP bigWig (cached). Bare-clone LOFTEE and check the pinned commit exists.
2. **GERP:** concatenate the seven region bedGraphs, sort, `bedGraphToBigWig` with GRCh38 lengths of the five bare-named contigs.
3. **Ancestral FASTA:** extract `homo_sapiens_ancestor_{1,2,10,19,22}.fa` from the tarball; `scripts/mask_ancestor.py` checks each is one record of the GRCh38 length, sets everything outside R1–R7 to `N`, and writes it under both names (`22`, `chr22`), 100 bases per line. `bgzip`, `samtools faidx`.
4. **PhyloCSF:** `scripts/make_phylocsf.py synthetic` (above). `PRAGMA page_size=1024`, `VACUUM`, rows sorted, so the SQLite bytes are stable.
5. **Plugin:** `git archive --prefix=loftee/ <commit> | gzip -n -9`.
6. Manifest (content hashes independent of compression) and `SHA256SUMS`.

**Determinism:** no random steps (the synthetic scores are a seeded hash). Byte-identical across rebuilds with the same tools (checked 2026-12-02: three builds, `--verify` passes; UCSC tools 482, samtools/htslib 1.25, Python 3.12 sqlite3). Other htslib/zlib/SQLite versions may change bytes but not content; the manifest's content hashes cover that case.

## Checked with VEP 113 (`check_vep.sh` → `vep_check.md`)

`check_vep.sh --cache <ref_vep_cache_113_GRCh38_panel.tar.gz>` runs VEP 113 (`ensemblorg/ensembl-vep:release_113.4`, pinned by digest) offline in docker with the panel VEP cache (`ref-vep-cache`), the panel FASTA (`ref-grch38-fasta`), and LOFTEE loaded from this release's tarball, on the 1,634 core-fixture variants within 10 bp of a protein-coding CDS in R1–R7. Result on 2026-12-02: all 1,634 annotated; 62 LoF rows (HC 51, LC 11) over 28 variants; `GERP_DIST` non-zero on 41 of 46 rows (GERP bigWig read); `ANN_ORF` on 46 rows and `PHYLOCSF_UNLIKELY_ORF` / `PHYLOCSF_WEAK` flags present (PhyloCSF db read); ancestral allele found for 12,701 of 12,933 SNV rows and one `ANC_ALLELE` filter (ancestral FASTA read); `END_TRUNC` 10. All checks PASS.

## Using it

```bash
mkdir loftee_db && tar -xzf loftee-grch38-a46b502.tar.gz -C loftee_db   # -> loftee_db/loftee/
vep ... --dir_plugins loftee_db/loftee \
  --plugin LoF,loftee_path:loftee_db/loftee,human_ancestor_fa:human_ancestor.fa.gz,conservation_file:loftee.sql,gerp_bigwig:gerp_conservation_scores.homo_sapiens.GRCh38.bw
```

- LOFTEE's ancestral check calls `samtools faidx`. The official VEP image has **no samtools**; without it the check is silently skipped (no error). `check_vep.sh` mounts a samtools into the container; pipelines should make sure their VEP container has one.
- LOFTEE looks up GERP by the transcript's `seq_region_name`, which is bare (`22`) with the Ensembl VEP cache, so the bigWig uses bare names. A `chr`-named GTF/cache would get no GERP values (GERP_DIST 0, no error). The ancestral FASTA has both names.
- Only variants in R1–R7 get real GERP or ancestral values; elsewhere GERP is missing and the ancestor is `N`.
- `loftee.sql` scores are fake: fine for testing that the plugin runs and its flags appear, wrong for analysis. Real data: `DOWNLOAD.md`.

## Not included (and why)

- LOFTEE's own GRCh38 `human_ancestor.fa.gz` and GERP bigWig (personal.broadinstitute.org): the same kind of data is on the Ensembl FTP with a clear licence, at the Ensembl release VEP 113 uses.
- The real `loftee.sql`: no licence (above).
- Other chromosomes: no panel data there.
