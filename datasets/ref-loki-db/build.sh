#!/usr/bin/env bash
# REF_LOKI_DB: a mini LOKI knowledge database (loki.db, SQLite) for Biofilter 2.4.3, built with
# Biofilter's own loki-build.py from the NCBI Entrez Gene and dbSNP (b151) sources, with every
# source file cut down to the region panel. BUILD_PLAN step 9; decision in docs/DECISIONS.md.
#
#   build.sh                  build into out/ (removes any old out/ first)
#   build.sh --verify         build into a temp dir and compare against the committed SHA256SUMS
#   build.sh --sources FILE   build from a published loki_panel_sources.tar.gz (exact rebuild,
#                             no NCBI downloads needed); may be combined with --verify
#   build.sh --refresh        accept a new NCBI Gene snapshot (rewrites sources.manifest.tsv;
#                             publish the result as a new release version)
#
# Needs the nftk-test-data conda env (datasets/_common/environment.yml) on PATH (python + apsw).
# Inputs (cached in datasets/_common/cache/loki/, gitignored):
#   - Biofilter 2.4.3 release tarball (pinned sha256), for loki-build.py and biofilter.py
#   - dbSNP b151 GRCh38 chromosome reports chr_{1,2,10,19,22}.txt.gz + RsMergeArch.bcp.gz
#     (frozen by NCBI in 2018; pinned md5 below)
#   - NCBI Gene human rows of gene_info / gene2refseq / gene_history / gene2ensembl /
#     gene_refseq_uniprotkb_collab (daily-updated upstream: the filtered snapshot is pinned by
#     sources.manifest.tsv and published as loki_panel_sources.tar.gz) + ARCHIVE/gene2unigene
#   - positions of the shared 1000G panel subset (datasets/_common/fetch_1kg_panel.sh)
#
# Output (out/, published as release ref-loki-db-v<N>):
#   loki_panel.db                 finalized LOKI database (Biofilter: --knowledge loki_panel.db)
#   loki_panel_sources.tar.gz     the filtered loader inputs (loki-build.py --from-archive)
#   loki_panel.manifest.tsv       table row counts + sha256 of the SQL dump
#   SHA256SUMS
set -euo pipefail
export LC_ALL=C TZ=UTC

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
COMMON="$(cd "${HERE}/../_common" && pwd)"
CACHE="${COMMON}/cache/loki"
PANEL_VCF="${COMMON}/cache/1kg_panel/1kGP_30x_panel500.vcf.gz"
REGIONS_BED="${COMMON}/regions.bed"
BACKBONE_BED="${COMMON}/backbone_chr22_hm3.bed"
MANIFEST="${HERE}/sources.manifest.tsv"
P="loki_panel"

# ---- pinned sources ----------------------------------------------------------------------
BIOFILTER_VERSION="2.4.3"
BIOFILTER_URL="https://github.com/RitchieLab/biofilter/releases/download/Biofilter-${BIOFILTER_VERSION}/biofilter-${BIOFILTER_VERSION}.tar.gz"
BIOFILTER_SHA256="ad0c095445d2a8ea9260d205328fdcf27aec8a5f242d10fe08479f8f2f4fa54d"
DBSNP_BASE="https://ftp.ncbi.nih.gov/snp/organisms/human_9606"
# dbSNP b151 (GRCh38.p7) files, unchanged on the NCBI FTP since 2018-02 (md5 = NCBI's .md5 files)
declare -A DBSNP_MD5=(
    [chr_1.txt.gz]=aba8457b87324f0d71a758c27604abec
    [chr_2.txt.gz]=3448cbf714dd04472b43e8b974b071ed
    [chr_10.txt.gz]=3003165b0124bad40dbc15308aa5dbf6
    [chr_19.txt.gz]=61e5df6aa5508a28a4a8fef242a800d7
    [chr_22.txt.gz]=3a6e2721c14922c375dc00e2fa437b8d
    [RsMergeArch.bcp.gz]=f4dc86a9f656be17d98c2dfe7a02a1a3
)
GENE_BASE="https://ftp.ncbi.nih.gov/gene/DATA"
# file in the LOKI cache dir -> path under GENE_BASE, and the column holding the NCBI tax id
GENE_FILES=(
    "Homo_sapiens.gene_info.gz GENE_INFO/Mammalia/Homo_sapiens.gene_info.gz 1"
    "gene2refseq.gz gene2refseq.gz 1"
    "gene_history.gz gene_history.gz 1"
    "gene2ensembl.gz gene2ensembl.gz 1"
    "gene_refseq_uniprotkb_collab.gz gene_refseq_uniprotkb_collab.gz 3"
    "gene2unigene ARCHIVE/gene2unigene 0"
)
# ---- panel cut (DECISIONS.md) --------------------------------------------------------------
GENE_PAD_BP=0                 # genes overlapping R1-R7 or the chr22 backbone span (as in D5)
FIXED_TIME="2026-12-02 00:00:00"  # replaces the build-time timestamps LOKI stores

log() { printf '[ref-loki-db] %s\n' "$*" >&2; }

fetch_biofilter() {
    local tgz="${CACHE}/biofilter-${BIOFILTER_VERSION}.tar.gz"
    mkdir -p "${CACHE}"
    if [[ ! -s "${tgz}" ]]; then
        log "fetching Biofilter ${BIOFILTER_VERSION}"
        curl -fsSL --retry 5 -o "${tgz}.part" "${BIOFILTER_URL}"
        mv "${tgz}.part" "${tgz}"
    fi
    echo "${BIOFILTER_SHA256}  ${tgz}" | sha256sum -c --quiet - || { log "Biofilter tarball checksum mismatch"; exit 1; }
}

fetch_dbsnp() {
    local d="${CACHE}/dbsnp_b151" f url
    mkdir -p "${d}"
    for f in "${!DBSNP_MD5[@]}"; do
        if [[ "${f}" == RsMergeArch* ]]; then url="${DBSNP_BASE}/database/organism_data/${f}"; else url="${DBSNP_BASE}/chr_rpts/${f}"; fi
        if [[ ! -s "${d}/${f}" ]] || ! echo "${DBSNP_MD5[${f}]}  ${d}/${f}" | md5sum -c --quiet - 2>/dev/null; then
            log "fetching dbSNP b151 ${f}"
            curl -fsSL --retry 5 -o "${d}/${f}.part" "${url}"
            echo "${DBSNP_MD5[${f}]}  ${d}/${f}.part" | md5sum -c --quiet - || { log "md5 mismatch for ${f}"; exit 1; }
            mv "${d}/${f}.part" "${d}/${f}"
        fi
    done
}

# NCBI Gene changes daily, so one human-only snapshot is kept in the cache and reused.
fetch_gene() {
    local d="${CACHE}/ncbi_gene" line name path taxcol
    mkdir -p "${d}"
    for line in "${GENE_FILES[@]}"; do
        read -r name path taxcol <<< "${line}"
        [[ -s "${d}/${name}.human.gz" ]] && continue
        log "streaming NCBI Gene ${path} (human rows only)"
        curl -fsSI --retry 5 "${GENE_BASE}/${path}" | tr -d '\r' \
            | awk -v f="${name}" 'tolower($1)=="last-modified:" {sub(/^[^:]*: /,""); print f"\t"$0}' > "${d}/${name}.last_modified"
        if [[ "${taxcol}" == 0 ]]; then
            curl -fsSL --retry 5 "${GENE_BASE}/${path}" | gzip -n > "${d}/${name}.human.gz.part"
        else
            curl -fsSL --retry 5 "${GENE_BASE}/${path}" | gzip -dc \
                | awk -F'\t' -v c="${taxcol}" 'NR==1 || $c=="9606"' | gzip -n > "${d}/${name}.human.gz.part"
        fi
        mv "${d}/${name}.human.gz.part" "${d}/${name}.human.gz"
    done
}

ensure_panel_vcf() {
    if [[ ! -s "${PANEL_VCF}" ]]; then
        log "shared 1000G subset missing; running _common/fetch_1kg_panel.sh (about 10 min)"
        "${COMMON}/fetch_1kg_panel.sh"
    fi
}

# sha256 of the uncompressed content of each loader input (independent of gzip bytes)
content_sums() {
    local f
    (cd "$1" && find entrez dbsnp -type f | sort | while read -r f; do
        printf '%s  %s\n' "$(gzip -dcf "${f}" | sha256sum | cut -d' ' -f1)" "${f}"
    done)
}

# deterministic tar.gz of a directory's entrez/ and dbsnp/ subdirectories
pack_sources() {
    local src="$1" dest="$2"
    tar -C "${src}" --sort=name --mtime="${FIXED_TIME}Z" --owner=0 --group=0 --numeric-owner \
        --mode='u=rw,go=r,a+X' -cf - entrez dbsnp | gzip -n -9 > "${dest}"
}

make_sources() {
    local w="$1" src="$1/src"
    mkdir -p "${src}"
    # positions of every record in the shared 1000G panel subset (R1-R7 + chr22 backbone)
    bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\n' "${PANEL_VCF}" > "${w}/panel_positions.tsv"
    python3 -I "${HERE}/scripts/filter_sources.py" \
        --regions "${REGIONS_BED}" --backbone "${BACKBONE_BED}" --pad "${GENE_PAD_BP}" \
        --positions "${w}/panel_positions.tsv" \
        --gene-dir "${CACHE}/ncbi_gene" --dbsnp-dir "${CACHE}/dbsnp_b151" \
        --out "${src}" --counts "${w}/source_counts.tsv"
    content_sums "${src}" > "${w}/sources.sha256"
}

check_manifest() {
    local w="$1"
    if [[ "${REFRESH}" == 1 ]]; then
        { printf '# sha256 of the filtered LOKI loader inputs (build.sh make_sources). NCBI Gene snapshot:\n'
          sed 's/^/# /' "${CACHE}"/ncbi_gene/*.last_modified
          cat "${w}/sources.sha256"; } > "${MANIFEST}"
        log "rewrote ${MANIFEST}"
    fi
    if ! diff <(grep -v '^#' "${MANIFEST}") "${w}/sources.sha256" >&2; then
        log "filtered sources differ from sources.manifest.tsv (the cached NCBI Gene snapshot is not"
        log "the pinned one). For an exact rebuild use --sources with the published"
        log "loki_panel_sources.tar.gz; to accept the new snapshot use --refresh and publish a new version."
        exit 1
    fi
}

build() {
    local out="$1" w="$1/tmp" bf
    mkdir -p "${w}"
    fetch_biofilter
    bf="${w}/biofilter"
    mkdir -p "${bf}"
    tar -xzf "${CACHE}/biofilter-${BIOFILTER_VERSION}.tar.gz" -C "${bf}" --strip-components=1 \
        --no-same-owner --warning=no-unknown-keyword

    if [[ -n "${SOURCES_TGZ}" ]]; then
        log "using published sources ${SOURCES_TGZ}"
        mkdir -p "${w}/src"
        tar -xzf "${SOURCES_TGZ}" -C "${w}/src" --no-same-owner
        content_sums "${w}/src" > "${w}/sources.sha256"
        check_manifest "${w}"
    else
        fetch_dbsnp
        fetch_gene
        ensure_panel_vcf
        make_sources "${w}"
        check_manifest "${w}"
    fi
    pack_sources "${w}/src" "${out}/${P}_sources.tar.gz"

    # loki-build.py, unmodified, offline (--cache-only) from the filtered archive.
    # LOKI assigns row ids while iterating Python sets of strings, so the hash seed is fixed
    # (PYTHONHASHSEED=0). -I would ignore that variable, so isolation is done by hand instead:
    # no user site (-s), no script/cwd on sys.path (-P), PYTHON* path variables unset, and an
    # empty working directory.
    log "running loki-build.py (entrez, dbsnp)"
    mkdir -p "${w}/lokitmp"
    (cd "${w}/lokitmp" && env -u PYTHONPATH -u PYTHONHOME -u PYTHONSTARTUP PYTHONHASHSEED=0 \
    python3 -s -P "${HERE}/scripts/run_loki.py" "${bf}" "${bf}/loki-build.py" \
        --knowledge "${w}/${P}.db" --from-archive "${out}/${P}_sources.tar.gz" --cache-only \
        --temp-directory "${w}/lokitmp" --update entrez dbsnp \
        --option dbsnp merges=yes,roles=no --finalize --verbose) > "${w}/loki-build.log" 2>&1 \
        || { tail -40 "${w}/loki-build.log" >&2; exit 1; }
    if grep -q 'ERROR' "${w}/loki-build.log"; then grep 'ERROR' -A5 "${w}/loki-build.log" >&2; exit 1; fi

    # replace build-time timestamps, compact, write counts + a content hash
    python3 -I "${HERE}/scripts/normalize_db.py" "${w}/${P}.db" "${FIXED_TIME}" "${out}/${P}.manifest.tsv"
    mv "${w}/${P}.db" "${out}/${P}.db"

    # smoke test: Biofilter 2.4.3 annotates key panel positions with rsIDs and genes
    python3 -I "${HERE}/scripts/check_db.py" "${bf}" "${out}/${P}.db" "${w}/check" >&2

    [[ -s "${w}/source_counts.tsv" ]] && log "filtered source rows:" && cat "${w}/source_counts.tsv" >&2
    rm -rf "${w}"
    (cd "${out}" && find . -type f ! -name SHA256SUMS -printf '%P\n' | sort | xargs -d '\n' sha256sum) > "${out}/SHA256SUMS"
}

MODE="build"; SOURCES_TGZ=""; REFRESH=0
while [[ $# -gt 0 ]]; do
    case "$1" in
        --verify) MODE="verify" ;;
        --refresh) REFRESH=1 ;;
        --sources) SOURCES_TGZ="$(cd "$(dirname "$2")" && pwd)/$(basename "$2")"; shift ;;
        *) echo "usage: $0 [--verify] [--refresh] [--sources loki_panel_sources.tar.gz]" >&2; exit 2 ;;
    esac
    shift
done

case "${MODE}" in
    build)
        rm -rf "${HERE}/out"
        mkdir -p "${HERE}/out"
        build "${HERE}/out"
        log "wrote ${HERE}/out ($(du -sh "${HERE}/out" | cut -f1))"
        if [[ -f "${HERE}/SHA256SUMS" ]]; then
            diff "${HERE}/SHA256SUMS" "${HERE}/out/SHA256SUMS" && log "matches committed SHA256SUMS"
        fi
        ;;
    verify)
        [[ -s "${HERE}/SHA256SUMS" ]] || { log "no committed SHA256SUMS to verify against"; exit 1; }
        tmp="$(mktemp -d)"
        trap 'rm -rf "${tmp}"' EXIT
        build "${tmp}"
        diff "${HERE}/SHA256SUMS" "${tmp}/SHA256SUMS"
        log "verify OK: rebuild matches SHA256SUMS"
        ;;
esac
