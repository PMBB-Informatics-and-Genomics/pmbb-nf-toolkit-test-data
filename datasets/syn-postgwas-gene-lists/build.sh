#!/usr/bin/env bash
# SYN_POSTGWAS_GENE_LISTS: synthetic gene-level outputs of the post-GWAS MAGMA / TWAS / SMR
# modules over the region panel's genes, with planted overlaps with the REF_MSIGDB fixture.
# BUILD_PLAN step 6; see PROVENANCE.md and the decision entry in docs/DECISIONS.md.
#
#   build.sh            build into out/ (removes any old out/ first)
#   build.sh --verify   build into a temp dir and compare against the committed SHA256SUMS
#
# Needs the nftk-test-data conda env (datasets/_common/environment.yml) on PATH.
# Input: the REF_MSIGDB fixture, rebuilt here by datasets/ref-msigdb/build.sh --out (same pinned
# sources, byte-identical to release ref-msigdb-v1), for the gene universe and the gene sets.
#
# Output (out/), prefix nftk_postgwas:
#   .magma.genes.out  .{magma,twas,smr}.genes.tsv  .scdrs.gs  .scdrs.zscore.tsv
#   .pathway_overlap.tsv  .truth.tsv  SHA256SUMS
set -euo pipefail
export LC_ALL=C

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
COMMON="$(cd "${HERE}/../_common" && pwd)"
MSIGDB_DIR="$(cd "${HERE}/../ref-msigdb" && pwd)"
MSIGDB_PREFIX="nftk_panel_msigdb"
P="nftk_postgwas"
MODE="${1:-build}"

log() { printf '[syn-postgwas-gene-lists] %s\n' "$*" >&2; }

build() {
    local out="$1" w="$1/tmp"
    mkdir -p "${w}/msigdb"
    "${MSIGDB_DIR}/build.sh" --out "${w}/msigdb"
    # the gene sets must be the ones published in ref-msigdb (same checksums)
    diff "${MSIGDB_DIR}/SHA256SUMS" "${w}/msigdb/SHA256SUMS" > /dev/null \
        || { log "ref-msigdb rebuild differs from its committed SHA256SUMS"; exit 1; }
    python3 -I "${HERE}/scripts/make_lists.py" "${w}/msigdb" "${MSIGDB_PREFIX}" "${COMMON}/regions.bed" "${out}" "${P}"
    rm -rf "${w}"
    (cd "${out}" && find . -type f ! -name SHA256SUMS -printf '%P\n' | sort | xargs -d '\n' sha256sum) > "${out}/SHA256SUMS"
}

case "${MODE}" in
    build)
        rm -rf "${HERE}/out"
        build "${HERE}/out"
        log "done: $(du -sh "${HERE}/out" | cut -f1)"
        ;;
    --verify)
        [[ -s "${HERE}/SHA256SUMS" ]] || { log "no committed SHA256SUMS to verify against"; exit 1; }
        tmp="$(mktemp -d)"
        trap 'rm -rf "${tmp}"' EXIT
        build "${tmp}"
        diff "${HERE}/SHA256SUMS" "${tmp}/SHA256SUMS"
        log "verify OK: rebuild matches SHA256SUMS"
        ;;
    *) echo "usage: $0 [--verify]" >&2; exit 2 ;;
esac
