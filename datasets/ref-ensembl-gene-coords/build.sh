#!/usr/bin/env bash
# REF_ENSEMBL_GENE_COORDS: Ensembl 113 GRCh38 gene coordinates sliced to the region panel
# (R1-R7 + the chr22 backbone span). BUILD_PLAN step 6; see PROVENANCE.md.
#
#   build.sh            build into out/ (removes any old out/ first)
#   build.sh --verify   build into a temp dir and compare against the committed SHA256SUMS
#
# Needs the nftk-test-data conda env (datasets/_common/environment.yml) on PATH.
# Input: Homo_sapiens.GRCh38.113.gtf.gz. Uses the copy build_panel.sh caches in
# datasets/_common/cache/panel/ if present, otherwise downloads it to datasets/_common/cache/gene_coords/.
# Both are checked against the pinned sha256.
#
# Output (out/, published as release ref-ensembl-gene-coords-v<N>), prefix ensembl113_grch38_panel:
#   .genes.tsv               gene_id chromosome seq_region_start seq_region_end gene_symbol
#                            (SAIGE ExWAS / ExWAS_Meta_Analysis gene_location_file layout)
#   .genes.plink_clump.tsv   gene_id chrom start end gene_symbol (post-GWAS locus_definition layout)
#   .gtf.gz + .gtf.gz.tbi    every GTF line of the same genes, chr-prefixed, position-sorted, bgzipped
#   .manifest.tsv            gene counts
#   SHA256SUMS
set -euo pipefail
export LC_ALL=C

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
COMMON="$(cd "${HERE}/../_common" && pwd)"
P="ensembl113_grch38_panel"
MODE="${1:-build}"

# ---- pinned source ------------------------------------------------------------------------
GTF_URL="https://ftp.ensembl.org/pub/release-113/gtf/homo_sapiens/Homo_sapiens.GRCh38.113.gtf.gz"
GTF_SHA256="62f1709b40e083ce9d4cdc64a86b5ffec2c5d5371434bb7095c74dc89079c466"
GTF_PANEL_CACHE="${COMMON}/cache/panel/Homo_sapiens.GRCh38.113.gtf.gz"
GTF_OWN_CACHE="${COMMON}/cache/gene_coords/Homo_sapiens.GRCh38.113.gtf.gz"

log() { printf '[ref-ensembl-gene-coords] %s\n' "$*" >&2; }

GTF=""
ensure_inputs() {
    if [[ -s "${GTF_PANEL_CACHE}" ]]; then
        GTF="${GTF_PANEL_CACHE}"
    else
        GTF="${GTF_OWN_CACHE}"
        if [[ ! -s "${GTF}" ]]; then
            log "downloading Ensembl 113 GTF (64 MB)"
            mkdir -p "$(dirname "${GTF}")"
            curl -sSfL --retry 3 -o "${GTF}.part" "${GTF_URL}"
            mv "${GTF}.part" "${GTF}"
        fi
    fi
    echo "${GTF_SHA256}  ${GTF}" | sha256sum -c --quiet - \
        || { log "sha256 mismatch for ${GTF}"; exit 1; }
}

build() {
    local out="$1" w="$1/tmp"
    mkdir -p "${w}"
    python3 -I "${HERE}/make_gene_coords.py" "${GTF}" "${COMMON}/regions.bed" \
        "${COMMON}/backbone_chr22_hm3.bed" "${w}" "${P}"
    mv "${w}/${P}.genes.tsv" "${w}/${P}.genes.plink_clump.tsv" "${out}/"
    bgzip -c "${w}/${P}.gtf" > "${out}/${P}.gtf.gz"
    tabix -p gff "${out}/${P}.gtf.gz"
    {
        printf 'key\tvalue\n'
        printf 'source\tEnsembl 113 Homo_sapiens.GRCh38.113.gtf.gz (sha256 %s)\n' "${GTF_SHA256}"
        cat "${w}/${P}.genes_per_part.tsv"
        printf 'content_sha256.gtf\t%s\n' "$(sha256sum < "${w}/${P}.gtf" | cut -d' ' -f1)"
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
