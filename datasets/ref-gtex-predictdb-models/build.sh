#!/usr/bin/env bash
# REF_GTEX_PREDICTDB_MODELS: GTEx v8 MASHR PredictDB models (eQTL + sQTL) and covariances,
# cut down to the region panel R1-R7 for 3 tissues. BUILD_PLAN step 9.
#
#   build.sh            build into out/ (removes any old out/ first)
#   build.sh --verify   build into a temp dir and compare against the committed SHA256SUMS
#
# Needs the nftk-test-data conda env (datasets/_common/environment.yml) on PATH.
# Input: Zenodo record 3518299 (CC BY 4.0), the official PredictDB download, cached in
# datasets/_common/cache/predictdb/ (about 1 GB; only the two model tars are big). Each file
# must match the size and md5 Zenodo publishes for it. Zenodo answers some networks with
# HTTP 403 ("unusual traffic"); build on a GitHub runner then (build-dataset workflow).
#
# Output (out/, published as release ref-gtex-predictdb-models-v<N>):
#   gtex_v8_mashr_panel.tar.gz   upstream layout:
#       eqtl/mashr/mashr_<T>.db, eqtl/mashr/mashr_<T>.txt.gz   (S-PrediXcan covariance)
#       sqtl/mashr/mashr_<T>.db, sqtl/mashr/mashr_<T>.txt.gz
#       gtex_v8_expression_mashr_snp_smultixcan_covariance.txt.gz
#       gtex_v8_splicing_mashr_snp_smultixcan_covariance.txt.gz
#   gtex_v8_mashr_panel.manifest.tsv   counts + content hashes
#   SHA256SUMS
set -euo pipefail
export LC_ALL=C

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
COMMON="$(cd "${HERE}/../_common" && pwd)"
CACHE="${COMMON}/cache/predictdb"
REGIONS_BED="${COMMON}/regions.bed"
FILTER=(python3 -I "${HERE}/scripts/filter_models.py")
P="gtex_v8_mashr_panel"
MODE="${1:-build}"

# ---- pinned source: Zenodo 10.5281/zenodo.3518299 (v1, 2019-10-24), CC BY 4.0 -------------
ZENODO="https://zenodo.org/records/3518299/files"
# file  size_bytes  md5 (from the Zenodo record API)
SOURCES=(
    "mashr_eqtl.tar 262092800 87f3470bf2676043c748b684fb35fa7d"
    "mashr_sqtl.tar 668825600 fa9167cfd2a9699f9f58ad04781e9576"
    "gtex_v8_expression_mashr_snp_smultixcan_covariance.txt.gz 34851462 dda0eedeb842cfc272e76ad432753d73"
    "gtex_v8_splicing_mashr_snp_smultixcan_covariance.txt.gz 12221486 443d7912cfa248fa7bb06e9b988217ed"
    "README.md 7479 8ae69f25c12e164f4edea27ea1eb555c"
)
# ---- tissues kept (DECISIONS: lipid/T2D-relevant + the most-used PrediXcan tissue) ----------
TISSUES=(Whole_Blood Liver Adipose_Subcutaneous)

log() { printf '[ref-gtex-predictdb-models] %s\n' "$*" >&2; }

file_ok() { # path size md5
    [[ -s "$1" ]] && [[ "$(stat -c %s "$1")" -eq "$2" ]] \
        && [[ "$(md5sum "$1" | cut -d' ' -f1)" == "$3" ]]
}

fetch() { # name size md5
    local name="$1" size="$2" md5="$3" dest="${CACHE}/$1" part="${CACHE}/$1.part"
    if file_ok "${dest}" "${size}" "${md5}"; then return 0; fi
    mkdir -p "${CACHE}"
    log "fetching ${name} from Zenodo"
    rm -f "${part}"
    curl -fsSL --retry 5 --retry-delay 30 -o "${part}" "${ZENODO}/${name}?download=1" \
        || { log "${name}: download failed (Zenodo may block this network: use a GitHub runner)"; exit 1; }
    file_ok "${part}" "${size}" "${md5}" || { log "${name}: size/md5 mismatch"; rm -f "${part}"; exit 1; }
    mv "${part}" "${dest}"
}

ensure_inputs() {
    local s
    for s in "${SOURCES[@]}"; do
        # shellcheck disable=SC2086  # split "name size md5"
        fetch ${s}
    done
}

build() {
    local out="$1" w="$1/tmp" kind t
    local stage="${w}/stage"
    mkdir -p "${stage}/eqtl/mashr" "${stage}/sqtl/mashr" "${w}/src"

    : > "${w}/counts.tsv"
    for kind in eqtl sqtl; do
        # Pull only the chosen tissues out of the upstream tar.
        local members=()
        for t in "${TISSUES[@]}"; do
            members+=("${kind}/mashr/mashr_${t}.db" "${kind}/mashr/mashr_${t}.txt.gz")
        done
        tar -xf "${CACHE}/mashr_${kind}.tar" -C "${w}/src" "${members[@]}"
        for t in "${TISSUES[@]}"; do
            local d="${kind}/mashr/mashr_${t}"
            "${FILTER[@]}" models "${REGIONS_BED}" "${w}/src/${d}.db" "${w}/src/${d}.txt.gz" \
                "${stage}/${d}.db" "${w}/cov.txt" "${w}/genes.${kind}.${t}.txt" \
                | sed "s/^/${kind}\t${t}\t/" >> "${w}/counts.tsv"
            bgzip -c "${w}/cov.txt" > "${stage}/${d}.txt.gz"
        done
        sort -u "${w}"/genes."${kind}".*.txt > "${w}/genes.${kind}.txt"
    done

    # S-MultiXcan (cross-tissue) covariances: genes kept in any chosen tissue, panel variants.
    local mx
    for kind in expression splicing; do
        mx="gtex_v8_${kind}_mashr_snp_smultixcan_covariance.txt.gz"
        local gl="${w}/genes.eqtl.txt"; [[ "${kind}" == splicing ]] && gl="${w}/genes.sqtl.txt"
        "${FILTER[@]}" mxcov "${REGIONS_BED}" "${gl}" "${CACHE}/${mx}" "${w}/mx.txt" \
            | sed "s/^/smultixcan\t${kind}\t/" >> "${w}/counts.tsv"
        bgzip -c "${w}/mx.txt" > "${stage}/${mx}"
    done
    cp "${CACHE}/README.md" "${stage}/README.upstream.md"

    # Region census over all upstream eQTL tissues (D1.6 follow-up), for the manifest.
    tar -xf "${CACHE}/mashr_eqtl.tar" -C "${w}/src" --wildcards 'eqtl/mashr/*.db'
    "${FILTER[@]}" census "${REGIONS_BED}" "${w}"/src/eqtl/mashr/*.db > "${w}/census.tsv"

    tar --sort=name --mtime='@0' --owner=0 --group=0 --numeric-owner --format=gnu \
        --mode='u=rw,go=r,a+X' -C "${stage}" -cf - README.upstream.md eqtl sqtl \
        gtex_v8_expression_mashr_snp_smultixcan_covariance.txt.gz \
        gtex_v8_splicing_mashr_snp_smultixcan_covariance.txt.gz | bgzip -c > "${out}/${P}.tar.gz"

    {
        printf 'section\tkey\tvalue\n'
        printf 'source\tzenodo_record\t10.5281/zenodo.3518299\n'
        printf 'source\ttissues\t%s\n' "$(IFS=,; echo "${TISSUES[*]}")"
        awk -F'\t' '$1=="smultixcan" {print "smultixcan_cov\t"$2"\t"$4; next}
                    {print $1"\t"$2".genes\t"$4; print $1"\t"$2".weights\t"$6;
                     print $1"\t"$2".cov_rows\t"$8; print $1"\t"$2".genes_partly_outside_panel_dropped\t"$10}' \
            "${w}/counts.tsv"
        awk -F'\t' 'NR>1 {print "eqtl_all_49_tissues\t"$1".genes_with_weight_in_region\t"$2;
                          print "eqtl_all_49_tissues\t"$1".genes_fully_in_region\t"$3}' "${w}/census.tsv"
        (cd "${stage}" && find . -type f -name '*.gz' | sort | while read -r f; do
            printf 'content_sha256\t%s\t%s\n' "${f#./}" "$(bgzip -dc "${f}" | sha256sum | cut -d' ' -f1)"
        done)
    } > "${out}/${P}.manifest.tsv"

    rm -rf "${w}"
    (cd "${out}" && find . -type f ! -name SHA256SUMS -printf '%P\n' | sort | xargs -d '\n' sha256sum) \
        > "${out}/SHA256SUMS"
}

case "${MODE}" in
    build)
        ensure_inputs
        rm -rf "${HERE}/out"
        mkdir -p "${HERE}/out"
        build "${HERE}/out"
        cp "${HERE}/out/${P}.manifest.tsv" "${HERE}/manifest.tsv"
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
