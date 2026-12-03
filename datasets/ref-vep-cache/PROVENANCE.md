# REF_VEP_CACHE: Ensembl VEP 113 GRCh38 offline cache, region panel slice

The Ensembl VEP release 113 **indexed** offline cache for `homo_sapiens` GRCh38 (`homo_sapiens/113_GRCh38/`), cut down to the region panel R1-R7 (`datasets/_common/regions.bed`: eleven whole 1 Mb cache bins). Transcripts, regulatory features, SIFT/PolyPhen, MANE, known variants with 1000G / gnomAD v4.1 frequencies and ClinVar significance all work offline inside the panel. BUILD_PLAN step 7.

Release: `ref-vep-cache-v1`. Rebuild: `conda run --no-capture-output -n nftk-test-data datasets/ref-vep-cache/build.sh` (about 2 min; fetches about 95 MB). `build.sh --verify` rebuilds into a temp dir and diffs against the committed `SHA256SUMS`. `build.sh --check` runs VEP 113 on the panel (see below). Built 2026-12-02.

## Use

```bash
gh release download ref-vep-cache-v1 --repo PMBB-Informatics-and-Genomics/pmbb-nf-toolkit-test-data \
    --pattern 'ref_vep_cache_113_GRCh38_panel.tar.gz'
mkdir -p vep_cache && tar -xzf ref_vep_cache_113_GRCh38_panel.tar.gz -C vep_cache
vep --offline --cache --dir_cache vep_cache --species homo_sapiens --assembly GRCh38 \
    --cache_version 113 --everything -i in.vcf -o out.vcf      # optionally --fasta (REF_GRCH38_FASTA) for HGVS
```

Variants outside R1-R7 (including the chr22 backbone outside R6/R7) annotate as `intergenic_variant` with no known-variant data: the cache has no bins there. The cache stores chromosomes as bare names (`1`, `22`), as VEP requires; VEP matches `chr`-prefixed input to them itself (checked: the input VCF is `chr`-prefixed).

## Files

| File | What |
|---|---|
| `ref_vep_cache_113_GRCh38_panel.tar.gz` | 95.7 MB (91 MiB). Extracts to `homo_sapiens/113_GRCh38/`: `info.txt`, `chr_synonyms.txt`, and for chromosomes 1, 2, 10, 19, 22 the panel bins `<start>-<end>.gz` (transcripts) and `<start>-<end>_reg.gz` (regulatory), plus `all_vars.gz` + `all_vars.gz.csi` (known variants, panel rows only). 32 files, 96 MB extracted (the files inside are already compressed). |
| `ref_vep_cache_113_GRCh38_panel.manifest.tsv` | Every file in the tarball: path, bytes, sha256, rows (for `all_vars.gz`). |
| `SHA256SUMS` | Checksums of the two assets. |

## Contents (v1)

- Bins (byte-identical to Ensembl's): chr1 55-56 Mb (R1); chr2 20-22 Mb (R2); chr10 112-114 Mb (R3); chr19 11-12 Mb (R4), 44-46 Mb (R5); chr22 36-37 Mb (R6), 43-44 Mb (R7).
- `all_vars.gz` rows: chr1 373,003; chr2 745,887; chr10 736,515; chr19 1,192,920; chr22 787,707 (3,836,032 in all). Before filtering 3,909,166; 70,416 COSMIC rows and 2,718 HGMD-PUBLIC rows removed (see "Not included").
- Cache metadata (`info.txt`, unchanged): GRCh38.p14, GENCODE 47, SIFT 6.2.1, PolyPhen 2.2.3, dbSNP 156, ClinVar 2024-04, 1000 Genomes phase 3, gnomAD exomes/genomes v4.1, regulatory build on.

## Sources

| What | Value |
|---|---|
| Canonical source | Ensembl release 113 indexed VEP cache, `https://ftp.ensembl.org/pub/release-113/variation/indexed_vep_cache/homo_sapiens_vep_113_GRCh38.tar.gz` (24.3 GB; BSD `sum` `59827 24329938` from that directory's `CHECKSUMS`) |
| Fetch route (default) | nf-core `annotation-cache` bucket on AWS Open Data, `https://annotation-cache.s3.eu-west-1.amazonaws.com/vep_cache/113_GRCh38/homo_sapiens/113_GRCh38/`: the same Ensembl tarball, extracted, so single bin files can be fetched and `all_vars.gz` read by remote tabix. |
| Pins | `sources.tsv`: size + MD5 of every fetched file and of each whole remote `all_vars.gz` (S3 single-part ETag = MD5), made by `scripts/pin_sources.sh` from the bucket listing on 2026-12-02. `build.sh` stops on any mismatch. |
| VEP for the check | `ensemblorg/ensembl-vep:release_113.4@sha256:d46fbc66e5ee1c90184d0ea7c692c76984bd9a0c7607ae83d5f3cbdfcc95767a` |
| Licence | Ensembl: "Ensembl imposes no restrictions on access to, or use of, the data provided" (https://www.ensembl.org/info/about/legal/disclaimer.html, checked 2026-12-02). The same page notes some included data "may be subject to third-party constraints"; see below. |

**Mirror vs Ensembl:** the mirror is a copy of Ensembl's tarball. Cross-check 2026-12-02: the first part of Ensembl's own tarball was streamed with `build.sh --from-ensembl` (`scripts/stream_cache.sh`, `scripts/tar_member.sh`) before it was stopped for speed (about 1 MB/s, 7 h for 24 GB). `1/55000001-56000000.gz` and `1/55000001-56000000_reg.gz` from Ensembl's stream had the same MD5 as the mirror, and the tar listing gave `1/all_vars.gz` the same size (1,706,817,388 bytes). `build.sh --from-ensembl` does the full check (whole-tarball `sum` against Ensembl's `CHECKSUMS`, then every file against `sources.tsv`).

**Third-party content and why redistribution is allowed:**

| In the cache | Terms | Kept? |
|---|---|---|
| Ensembl/GENCODE gene models, regulatory build, SIFT/PolyPhen predictions computed by Ensembl, MANE/RefSeq IDs | Ensembl: no restrictions; NCBI RefSeq: public domain | yes |
| dbSNP rsIDs, ClinVar significance (`clin_sig`, ClinVar synonyms) | NCBI: public domain | yes |
| 1000 Genomes phase 3 and gnomAD v4.1 allele frequencies | IGSR open; gnomAD CC0 | yes |
| PubMed IDs, UniProt / PharmGKB / OMIM variant cross-reference IDs (`var_synonyms`; 252 rows carry an OMIM ID) | identifiers only; UniProt CC BY 4.0, PharmGKB CC BY-SA 4.0 (attribution given here) | yes |
| COSMIC somatic mutations (`COSV…` rows, `COSMIC::` synonyms) | COSMIC licence: non-commercial, no redistribution | **removed** |
| HGMD-PUBLIC mutation positions (`CM…`/`CS…`/`CD…` rows) | HGMD licence: no redistribution | **removed** |

So the redistributed data are Ensembl's own (no restrictions) plus public-domain/open data. This resolves the TODO item "VEP cache licence and redistribution terms for a cut-down cache". Nothing is derived from PMBB.

## Steps (`build.sh`)

1. **Bins:** from `regions.bed` (each region must start and end on a 1 Mb boundary, else the build fails) list the bin files `<chr>/<N*1e6+1>-<(N+1)*1e6>.gz` and `_reg.gz`.
2. **Fetch** (once, into `datasets/_common/cache/vep_cache/src/`, gitignored): `info.txt`, `chr_synonyms.txt`, the 22 bin files and the five `all_vars.gz.csi` indexes, each checked against `sources.tsv`. For each panel chromosome, check the remote `all_vars.gz` size and ETag, then `tabix <remote all_vars.gz>##idx##<local csi> <chr>:<start>-<end>` for each region (bare chromosome names).
3. **Filter `all_vars`:** drop rows whose allele string (col 7) is `COSMIC_MUTATION` or `HGMD_MUTATION`; remove `COSMIC::…` entries from `var_synonyms` (col 13). The build fails if any `COSMIC`, `COSV`, `COSM` or `HGMD` string is left.
4. `bgzip` and `tabix -C -s 1 -b 5 -e 5` (the same CSI layout as Ensembl's: min_shift 14, depth 8).
5. Copy `info.txt`, `chr_synonyms.txt` and the bins unchanged; write the manifest; `tar --sort=name --format=gnu --owner=0 --group=0 --numeric-owner --mode=u=rwX,go=rX --mtime='2024-09-06 00:00:00' | gzip -n -6`.
6. `SHA256SUMS` from inside `out/`, as in `.github/workflows/build-dataset.yml`.

**Determinism:** no random steps. Two builds (one with a fresh fetch from an empty source cache, one `--verify`) gave identical `SHA256SUMS` on 2026-12-02 with htslib 1.25, GNU tar 1.34, gzip 1.10. Another gzip or tar version may change the tarball bytes but not the files inside; `--verify` then reports that the manifest (per-file sha256) still matches.

## VEP check (`build.sh --check`, report in `vep_check.md`)

VEP 113.4 (docker, `--network none`) `--offline --cache --everything` on the sites of the core fixture (`core-1kg-hg38-panel-geno-v1`) inside R1-R7, with the panel FASTA from `ref-grch38-fasta` if it is built locally (turns on HGVS; without it the check still runs and skips HGVSc/HGVSp). Result 2026-12-02, all checks passed:

- 95,005 variants in, 95,005 out; 585,453 rows, 568,779 on Ensembl transcripts; 85,408 variants with at least one transcript.
- Populated: Consequence, IMPACT, SYMBOL, Gene, Feature, BIOTYPE, CANONICAL, MANE_SELECT, SIFT, PolyPhen, DOMAINS, HGVSc, HGVSp, Existing_variation, AF + superpopulation AFs, gnomADe/gnomADg AF, MAX_AF, CLIN_SIG, PHENO, PUBMED, TSL, APPRIS, CCDS, ENSP, SWISSPROT, UNIPARC. SOMATIC is empty (COSMIC removed); MOTIF_NAME is empty (the 113 cache has no motif features in these bins).
- Key variants on their MANE Select transcript: PCSK9 R46L (missense, p.Arg46Leu) and C679X (stop_gained), TCF7L2 rs7903146 (intron), APOE rs429358 / rs7412 (missense, p.Cys130Arg / p.Arg176Cys), APOL1 G1 S342G / I384M (missense) and G2 (inframe_deletion, p.Asn388_Tyr389del), PNPLA3 I148M (missense).

## Not included (and why)

- Bins outside R1-R7, including the chr22 backbone: not needed for the VEP main path, and the full chromosome would be hundreds of MB.
- COSMIC and HGMD-PUBLIC records: their licences don't allow redistribution (above). Pipelines that need somatic annotations must use the full cache.
- The `merged` and `refseq` caches: the toolkit uses the Ensembl cache (`--cache_version 113`, no `--merged`).
- A FASTA: separate dataset `REF_GRCH38_FASTA` (`ref-grch38-fasta`).

## Re-cut for a new VEP release

Change `CACHE_VER`, `ENSEMBL_URL`, `ENSEMBL_SUM` (from `CHECKSUMS`), `VEP_IMAGE` and `TAR_MTIME` in `build.sh`; regenerate `sources.tsv` with `scripts/pin_sources.sh` (usage at its top; prepend the `path size md5` header line); build, run `--check`, publish as `ref-vep-cache-v<N+1>`.
