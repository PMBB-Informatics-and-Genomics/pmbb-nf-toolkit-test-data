# Provenance: `ref-loki-db` (REF_LOKI_DB)

A mini LOKI knowledge database for **Biofilter 2.4.3** (the version in the toolkit containers), covering the region panel only. It is built with Biofilter's own `loki-build.py` (unmodified) from NCBI Entrez Gene and dbSNP b151, with every loader input first cut down to the panel. BUILD_PLAN step 9 (extended tier).

Release: `ref-loki-db-v1`. Rebuild: `conda run --no-capture-output -n nftk-test-data datasets/ref-loki-db/build.sh` (about 2 min once the inputs are cached; the first run downloads about 3.5 GB of dbSNP reports).

- `build.sh --verify` rebuilds into a temp dir and diffs against `SHA256SUMS`.
- `build.sh --sources loki_panel_sources.tar.gz [--verify]` rebuilds from the published filtered inputs, with no NCBI downloads. This is the exact-rebuild path, because NCBI Gene changes daily (see "Determinism").
- `build.sh --refresh` accepts a new NCBI Gene snapshot. It rewrites `sources.manifest.tsv`, and the result must be published as a new release version.

## Assets

| File | Size | What |
|---|---|---|
| `loki_panel.db` | 22 MB | Finalized, optimized LOKI SQLite database (schema 3, `ucschg = 38`). Use as `biofilter.py --knowledge loki_panel.db`. |
| `loki_panel_sources.tar.gz` | 7.5 MB | The filtered loader inputs (`entrez/`, `dbsnp/`), in the exact file names and formats LOKI reads. `loki-build.py --from-archive` accepts it. |
| `loki_panel.manifest.tsv` | 1 KB | Row count of every table, LOKI settings, source versions and options, sha256 of the full SQL dump. |

Total 29 MB.

## Sources

| Source | URL | Version | Licence |
|---|---|---|---|
| Biofilter / LOKI code (used to build; not redistributed) | https://github.com/RitchieLab/biofilter/releases/download/Biofilter-2.4.3/biofilter-2.4.3.tar.gz | 2.4.3, sha256 `ad0c095445d2a8ea9260d205328fdcf27aec8a5f242d10fe08479f8f2f4fa54d` | MIT (GitHub repository licence) |
| dbSNP chromosome reports `chr_{1,2,10,19,22}.txt.gz` | https://ftp.ncbi.nih.gov/snp/organisms/human_9606/chr_rpts/ | dbSNP build 151, GRCh38.p7 (frozen on the FTP since 2018); md5 pinned in `build.sh` from NCBI's `.md5` files | NCBI: public domain, no restrictions on use or redistribution |
| dbSNP `RsMergeArch.bcp.gz` | https://ftp.ncbi.nih.gov/snp/organisms/human_9606/database/organism_data/RsMergeArch.bcp.gz | b151, md5 pinned | as above |
| NCBI Gene `GENE_INFO/Mammalia/Homo_sapiens.gene_info.gz` | https://ftp.ncbi.nih.gov/gene/DATA/ | snapshot Last-Modified 2026-12-01 08:20:49 GMT | NCBI: public domain |
| NCBI Gene `gene2refseq.gz` | same | 2026-12-01 08:11:26 GMT | NCBI: public domain |
| NCBI Gene `gene_history.gz` | same | 2026-12-01 08:11:40 GMT | NCBI: public domain |
| NCBI Gene `gene2ensembl.gz` | same | 2026-12-01 08:05:50 GMT | NCBI: public domain |
| NCBI Gene `gene_refseq_uniprotkb_collab.gz` | same | 2026-12-01 10:13:05 GMT | NCBI file; the UniProtKB accessions are UniProt data, CC BY 4.0 (attribution below) |
| NCBI Gene `ARCHIVE/gene2unigene` | same | 2019-06-19 (archived, frozen) | NCBI: public domain |
| Panel positions | `datasets/_common/cache/1kg_panel/1kGP_30x_panel500.vcf.gz` (built by `_common/fetch_1kg_panel.sh`, see `core-1kg-hg38-panel-geno`) | 1000 Genomes 30x NYGC, GRCh38 | used for positions only |
| Panel | `datasets/_common/regions.bed` (R1-R7), `datasets/_common/backbone_chr22_hm3.bed` | | |

NCBI policy: https://www.ncbi.nlm.nih.gov/home/about/policies/ <!-- scrub:allow: public NCBI URL, not a local path --> (NCBI places no restrictions on the use or distribution of the data in its molecular databases). UniProt: The UniProt Consortium, "UniProt: the Universal Protein Knowledgebase", CC BY 4.0, https://www.uniprot.org/help/license.

Why this may be redistributed: every row comes from NCBI public-domain databases. The only third-party content is the UniProtKB accession cross-references, which are CC BY 4.0 and are attributed here. No account is needed to download any source. Nothing is PMBB-derived.

Biofilter citation: Bush WS, Dudek SM, Ritchie MD. Biofilter: a knowledge-integration system for the multi-locus analysis of genome-wide association studies. Pac Symp Biocomput 2009. LOKI: Pendergrass SA et al., BioData Min 2013.

## Steps (`build.sh`)

1. **Fetch** (cached in `datasets/_common/cache/loki/`):
   - the Biofilter 2.4.3 tarball (sha256 checked);
   - the dbSNP b151 reports for the five panel chromosomes, plus `RsMergeArch` (md5 checked);
   - the NCBI Gene files, streamed with only the human rows kept (`tax_id = 9606`; `gene2unigene` has no tax column and is kept whole). Their `Last-Modified` headers are saved.
2. **Filter** (`scripts/filter_sources.py`, run with `python3 -I`). Row order and file formats are kept. Every `.gz` is a single gzip member, because LOKI reads only the first member.
   - **Genes:** every GeneID with a GRCh38 primary-assembly (`NC_`) placement in `gene2refseq` that overlaps one of R1-R7, or the chr22 backbone span (chr22:15,293,368-50,794,690), and that is in `gene_info`. This is the same rule as `ref-ensembl-gene-coords` / `ref-ncbi-gene-loc` (D5): overlap, not containment, and genes keep their real coordinates. All rows of those genes are kept in `gene_info`, `gene2refseq`, `gene_history`, `gene2ensembl` and `gene2unigene`. The `uniprotkb_collab` rows are kept for their RefSeq proteins.
   - **SNPs:** dbSNP report rows whose (chr, pos) equals the POS of a record in the shared 1000G panel subset. For indels POS+1 is also matched, because dbSNP reports a deletion at its first deleted base. Other chromosomes get header-only reports, so the loader still finds every file. `RsMergeArch` rows are kept when their current rs is kept.
3. **Check** the content sha256 of each filtered file against `sources.manifest.tsv`, then pack them into a deterministic `loki_panel_sources.tar.gz` (sorted, fixed mtime/owner, `gzip -n`).
4. **Build:** `loki-build.py --from-archive loki_panel_sources.tar.gz --cache-only --update entrez dbsnp --option dbsnp merges=yes,roles=no --finalize`. Biofilter is unmodified. `scripts/run_loki.py` adds four runtime shims so that the 2.4.3 code runs on the env's Python 3.12 + apsw 3.54:
   - a stub `wget` module (only used for downloads, which are off);
   - the `'rU'` open mode is mapped to `'r'`;
   - the `'SQLError: '` prefix is restored on apsw "no such database" errors, which `loki_db.py` string-matches;
   - `FileFinder.find_module` is re-added on top of `find_spec`.
   The dbSNP options are the LOKI defaults (`unvalidated=yes`, `suspect=no`, `withdrawn=no`), except `roles=no`. Roles need the dbSNP `b151_SNPContigLocusId` table (several GB), and the toolkit's Biofilter calls don't use roles.
5. **Normalise** (`scripts/normalize_db.py`): the build-time timestamps LOKI stores (`source.updated`, `source_file.modified`) are set to `2026-12-02 00:00:00`, then the file is VACUUMed, and the manifest is written.
6. **Smoke test** (`scripts/check_db.py`). It runs `biofilter.py` the way the toolkit's `BIOFILTER_POSITIONS` process does (`--annotate position_label snp position gene upstream downstream --ucsc-build-version 38`), on 8 key panel variants, and fails unless each gets the expected rsID and gene:

| Variant (core fixture ID) | rsID | Gene |
|---|---|---|
| chr1:55039974:G:T | rs11591147 | PCSK9 |
| chr2:21009323:G:A | rs693 | APOB |
| chr10:112998590:C:T | rs7903146 | TCF7L2 |
| chr19:11116926:C:T | rs688 | LDLR |
| chr19:44908684:T:C | rs429358 | APOE |
| chr19:44908822:C:T | rs7412 | APOE |
| chr22:36265988:T:G | rs60910145 | APOL1 |
| chr22:43928847:C:G | rs738409 | PNPLA3 |

## Contents

- 5,605 genes (`biopolymer`, all NCBI gene types, as a full LOKI build has): 569 protein-coding, 454 ncRNA, 395 pseudo, 4,117 biological-region, 70 other. 37,961 gene names/aliases (symbols, Entrez IDs, Ensembl IDs, RefSeq, UniProt, UniGene). Gene regions by chromosome: chr1 50, chr2 165, chr10 121, chr19 559, chr22 4,711 (some genes have more than one region).
- 249,498 SNP loci (`snp_locus`; 249,498 distinct rs) and 81,736 rs merges (`snp_merge`). By chromosome: chr1 18,740; chr2 36,573; chr10 36,802; chr19 68,673; chr22 88,710. All are at positions of the shared panel VCF.
- No group, pathway, GWAS or liftOver-chain sources. The toolkit only uses Biofilter for position → rsID / gene / upstream / downstream annotation.

## Determinism

`loki_panel.db` is byte-identical between rebuilds from the same inputs (`--verify` passes, and also with `--sources`). What was needed:
- **Fixed hash seed:** LOKI assigns row IDs while iterating Python sets of strings, so `loki-build.py` runs with `PYTHONHASHSEED=0`. `-I` would ignore that variable, so isolation is done by hand: `-s -P`, `PYTHONPATH`/`PYTHONHOME`/`PYTHONSTARTUP` unset, and an empty working directory.
- Fixed timestamps, then VACUUM.
- A deterministic tar.gz.

**Upstream drift:** NCBI Gene is updated daily. The build therefore checks the filtered inputs against `sources.manifest.tsv`. With a newer NCBI snapshot in an empty cache, a plain `build.sh` stops with a message. Rebuild exactly from the published `loki_panel_sources.tar.gz` (`--sources`), or accept the new snapshot (`--refresh`) and publish `ref-loki-db-v2`. dbSNP b151 is frozen.

## Caveats

- **Coordinates:** SNP loci are only at panel VCF positions. Genes are those overlapping R1-R7 or the chr22 backbone span, with their full NCBI coordinates, so a few extend past a region edge (min/max above). Chromosomes are stored as LOKI integers, as in every LOKI database. Biofilter accepts `chr22` or `22` in the position file.
- **Biofilter reports a gene only for positions it maps to an rsID.** Panel positions with no dbSNP b151 rs (new sites, or dbSNP "suspect" rs such as APOL1 G1 rs73885319, which LOKI drops by default) get only upstream/downstream genes. This is the same as with the full production LOKI.
- dbSNP b151 reports some indels at a shifted position (e.g. APOL1 G2 rs71785313 at 36266000, but at VCF POS 36265995), so a few panel indels have no rs.
- **Consumer compatibility:** tested in `python:3.10-slim` + Biofilter 2.4.3 (as in the Plink_2.0_GWAS Dockerfile) with apsw 3.39.4, 3.41.2 and 3.44.2: correct rsID and gene annotation. With **apsw ≥ 3.54 (the current pip default), stock Biofilter 2.4.3 crashes on opening any knowledge DB** (`apsw.SQLError: no such database: db`, see step 4), so the pipeline containers need `apsw<3.45` pinned.
