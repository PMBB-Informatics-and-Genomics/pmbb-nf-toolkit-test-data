#!/usr/bin/env bash
# REF_NCBI_GENE_LOC: NCBI GRCh38 protein-coding gene locations in the MAGMA NCBI38.gene.loc
# layout, built from the NCBI RefSeq annotation (not MAGMA's own file) and sliced to the region
# panel (R1-R7 + the chr22 backbone span). BUILD_PLAN step 6; see PROVENANCE.md.
#
#   build.sh            build into out/ (removes any old out/ first)
#   build.sh --verify   build into a temp dir and compare against the committed SHA256SUMS
#
# Needs the nftk-test-data conda env (datasets/_common/environment.yml) on PATH.
# Input: the NCBI RefSeq annotation release GCF_000001405.40-RS_2024_08 feature table (8.6 MB),
# downloaded once to datasets/_common/cache/gene_coords/ and checked against the pinned sha256.
#
# Output (out/, published as release ref-ncbi-gene-loc-v<N>), prefix NCBI38_RS_2024_08.panel:
#   .gene.loc        GeneID chr start end strand symbol (tab-separated, no header; bare
#                    chromosome numbers, because MAGMA rejects "chr22")
#   .manifest.tsv    gene counts
#   SHA256SUMS
set -euo pipefail
export LC_ALL=C

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
COMMON="$(cd "${HERE}/../_common" && pwd)"
P="NCBI38_RS_2024_08.panel"
MODE="${1:-build}"

# ---- pinned source ------------------------------------------------------------------------
NCBI_RELEASE="GCF_000001405.40-RS_2024_08"
FT_NAME="GCF_000001405.40_GRCh38.p14_feature_table.txt.gz"
FT_URL="https://ftp.ncbi.nlm.nih.gov/genomes/all/annotation_releases/9606/${NCBI_RELEASE}/${FT_NAME}"
FT_SHA256="c475b562d0d97a2958ce3968305923e6efaaefff54ffd294bc671eb7d78ed3d1"
FT="${COMMON}/cache/gene_coords/${FT_NAME}"

log() { printf '[ref-ncbi-gene-loc] %s\n' "$*" >&2; }

ensure_inputs() {
    if [[ ! -s "${FT}" ]]; then
        log "downloading NCBI ${NCBI_RELEASE} feature table (8.6 MB)"
        mkdir -p "$(dirname "${FT}")"
        curl -sSfL --retry 3 -o "${FT}.part" "${FT_URL}"
        mv "${FT}.part" "${FT}"
    fi
    echo "${FT_SHA256}  ${FT}" | sha256sum -c --quiet - \
        || { log "sha256 mismatch for ${FT}"; exit 1; }
}

build() {
    local out="$1" w="$1/tmp"
    mkdir -p "${w}"
    python3 -I "${HERE}/make_gene_loc.py" "${FT}" "${COMMON}/regions.bed" \
        "${COMMON}/backbone_chr22_hm3.bed" "${w}" "${P}"
    mv "${w}/${P}.gene.loc" "${out}/"
    {
        printf 'key\tvalue\n'
        printf 'source\tNCBI %s %s (sha256 %s)\n' "${NCBI_RELEASE}" "${FT_NAME}" "${FT_SHA256}"
        cat "${w}/${P}.genes_per_part.tsv"
    } > "${out}/${P}.manifest.tsv"
    rm -rf "${w}"
    (cd "${out}" && find . -type f ! -name SHA256SUMS -printf '%P\n' | sort | xargs -d '\n' sha256sum) > "${out}/SHA256SUMS"
}

case "${MODE}" in
    build)
        ensure_inputs
        rm -rf "${HERE}/out"
        mkdir -p "${HERE}/out"
        build "${HERE}/out"
        log "wrote ${HERE}/out ($(du -sh "${HERE}/out" | cut -f1))"
        if [[ -f "${HERE}/SHA256SUMS" ]]; then
            diff "${HERE}/SHA256SUMS" "${HERE}/out/SHA256SUMS" && log "matches committed SHA256SUMS"
        fi
        ;;
    --verify)
        [[ -s "${HERE}/SHA256SUMS" ]] || { log "no committed SHA256SUMS to verify against"; exit 1; }
        ensure_inputs
        tmp="$(mktemp -d)"
        trap 'rm -rf "${tmp}"' EXIT
        build "${tmp}"
        diff "${HERE}/SHA256SUMS" "${tmp}/SHA256SUMS"
        log "verify OK: rebuild matches SHA256SUMS"
        ;;
    *) echo "usage: $0 [--verify]" >&2; exit 2 ;;
esac
