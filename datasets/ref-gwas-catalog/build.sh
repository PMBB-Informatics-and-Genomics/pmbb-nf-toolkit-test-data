#!/usr/bin/env bash
# REF_GWAS_CATALOG: the NHGRI-EBI GWAS Catalog associations file (ontology-annotated,
# "v1.0.2" layout, 38 columns), release 2026-11-19, sliced to the region panel
# (R1-R7 in datasets/_common/regions.bed + the chr22 HapMap3 backbone positions).
# BUILD_PLAN step 6; see PROVENANCE.md and docs/DECISIONS.md.
#
#   build.sh            build into out/ (removes any old out/ first)
#   build.sh --verify   build into a temp dir and compare against the committed SHA256SUMS
#
# Needs the nftk-test-data conda env (datasets/_common/environment.yml) on PATH.
# Input: the pinned catalog zip, downloaded once into datasets/_common/cache/gwas-catalog/
# and checked against its pinned sha256.
#
# Output (out/, published as release ref-gwas-catalog-v<N>), prefix ref_gwas_catalog_panel:
#   .zip            one member, ref_gwas_catalog_panel.tsv (same layout as the upstream zip,
#                   so code that reads the downloaded zip can read this instead)
#   .tsv.gz         the same TSV, bgzipped
#   .manifest.tsv   row counts per region + content sha256 of the TSV
#   SHA256SUMS
set -euo pipefail
export LC_ALL=C

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
COMMON="$(cd "${HERE}/../_common" && pwd)"
CACHE="${COMMON}/cache/gwas-catalog"
REGIONS_BED="${COMMON}/regions.bed"
BACKBONE_BED="${COMMON}/backbone_chr22_hm3.bed"
P="ref_gwas_catalog_panel"
MODE="${1:-build}"

# ---- pinned source ------------------------------------------------------------------------
GWAS_DATE="2026/11/19"
GWAS_URL="https://ftp.ebi.ac.uk/pub/databases/gwas/releases/${GWAS_DATE}/gwas-catalog-associations_ontology-annotated-full.zip"
GWAS_SHA256="9267a9bf22809a2bffd8c630438625bb699a85203262d7cdf32d7cbc1c655f93"
GWAS_ZIP="${CACHE}/gwas-catalog-associations_ontology-annotated-full_${GWAS_DATE//\//-}.zip"

log() { printf '[ref-gwas-catalog] %s\n' "$*" >&2; }

ensure_inputs() {
    if [[ ! -s "${GWAS_ZIP}" ]]; then
        log "downloading GWAS Catalog release ${GWAS_DATE} (70 MB)"
        mkdir -p "${CACHE}"
        curl -sS --fail --location --retry 3 -o "${GWAS_ZIP}.part" "${GWAS_URL}"
        mv "${GWAS_ZIP}.part" "${GWAS_ZIP}"
    fi
    echo "${GWAS_SHA256}  ${GWAS_ZIP}" | sha256sum -c --quiet - \
        || { log "sha256 of ${GWAS_ZIP} differs from the pinned value"; exit 1; }
}

build() {
    local out="$1" w="$1/tmp"
    mkdir -p "${w}"
    python3 -I "${HERE}/scripts/slice_catalog.py" "${GWAS_ZIP}" "${REGIONS_BED}" "${BACKBONE_BED}" \
        "${w}/${P}.tsv" "${w}/manifest.tsv"
    local rows
    rows="$(tail -n +2 "${w}/${P}.tsv" | wc -l)"
    [[ "${rows}" -gt 0 ]] || { log "no rows kept"; exit 1; }
    {
        cat "${w}/manifest.tsv"
        printf 'release\t%s\n' "${GWAS_DATE//\//-}"
        printf 'source_url\t%s\n' "${GWAS_URL}"
        printf 'source_zip_sha256\t%s\n' "${GWAS_SHA256}"
        printf 'tsv_content_sha256\t%s\n' "$(sha256sum < "${w}/${P}.tsv" | cut -d' ' -f1)"
    } > "${out}/${P}.manifest.tsv"
    python3 -I "${HERE}/scripts/zip_tsv.py" "${w}/${P}.tsv" "${out}/${P}.zip"
    bgzip -c "${w}/${P}.tsv" > "${out}/${P}.tsv.gz"
    rm -rf "${w}"
    (cd "${out}" && find . -type f ! -name SHA256SUMS -printf '%P\n' | sort | xargs -d '\n' sha256sum) \
        > "${out}/SHA256SUMS"
    log "kept ${rows} associations; $(du -sh "${out}" | cut -f1) in ${out}"
}

case "${MODE}" in
    build)
        ensure_inputs
        rm -rf "${HERE}/out"
        mkdir -p "${HERE}/out"
        build "${HERE}/out"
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
