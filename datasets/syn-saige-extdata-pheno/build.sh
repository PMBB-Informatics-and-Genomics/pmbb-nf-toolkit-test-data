#!/usr/bin/env bash
# SYN_SAIGE_EXTDATA_PHENO: phenotype/covariate tables for the SAIGE package example samples
# (IDs 1a1..): the upstream SAIGE files and the test variants the SAIGE family and Plink_2.0_GWAS
# tests use (survival, exposures, missing-data edge cases, pheno lists, toy description table).
# BUILD_PLAN step 11; see PROVENANCE.md and the decision entry in docs/DECISIONS.md.
#
#   build.sh            build into out/ (removes any old out/ first)
#   build.sh --verify   build into a temp dir and compare against the committed SHA256SUMS
#
# Needs the nftk-test-data conda env (datasets/_common/environment.yml) on PATH (curl).
#
# manifest.tsv lists every output file: out_name, sha256, source, path. Sources are pinned commits:
#   SAIGE / SAIGE_ROOT  saigegit/SAIGE extdata/input (or repo root), GPL-3.0
#   SFAM                PMBB nf-toolkit SAIGE family public repo test_data/ (MIT; data derived
#                       from SAIGE extdata)
#   P2GWAS              PMBB nf-toolkit Plink 2.0 GWAS public repo test_data/
# Every file must match its manifest sha256 or the build fails.
set -euo pipefail
export LC_ALL=C

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
COMMON="$(cd "${HERE}/../_common" && pwd)"
CACHE="${COMMON}/cache/saige-extdata/by-sha256"
MANIFEST="${HERE}/manifest.tsv"
MODE="${1:-build}"
NAME="syn-saige-extdata-pheno"

RAW="https://raw.githubusercontent.com"
SAIGE_COMMIT="99f9346fb7c79841db490c81b5bcb7bf751b9df7"   # saigegit/SAIGE main, 2026-11-18 (v1.5.3)
SFAM_COMMIT="b4d489187efe2f7235e80e19e0a4d5b2483ae7e4"    # pmbb-nf-toolkit-saige-family main, 2026-11-30
P2GWAS_COMMIT="3fb77ea3bf32f4a3d10e92ec310a224db323f30c"  # pmbb-nf-toolkit-plink-2.0-gwas main

log() { printf '[%s] %s\n' "${NAME}" "$*" >&2; }
die() { log "ERROR: $*"; exit 1; }
sha_of() { sha256sum < "$1" | cut -d' ' -f1; }

source_url() {
    local src="$1" path="$2"
    case "${src}" in
        SAIGE)      echo "${RAW}/saigegit/SAIGE/${SAIGE_COMMIT}/extdata/input/${path}" ;;
        SAIGE_ROOT) echo "${RAW}/saigegit/SAIGE/${SAIGE_COMMIT}/${path}" ;;
        SFAM)       echo "${RAW}/PMBB-Informatics-and-Genomics/pmbb-nf-toolkit-saige-family/${SFAM_COMMIT}/test_data/${path}" ;;
        P2GWAS)     echo "${RAW}/PMBB-Informatics-and-Genomics/pmbb-nf-toolkit-plink-2.0-gwas/${P2GWAS_COMMIT}/test_data/${path}" ;;
        *)          die "unknown source ${src}" ;;
    esac
}

# Download every file once into the cache, keyed by sha256.
fetch() {
    mkdir -p "${CACHE}"
    local out sha src path url
    while IFS=$'\t' read -r out sha src path; do
        if [[ ! -s "${CACHE}/${sha}" ]] || [[ "$(sha_of "${CACHE}/${sha}")" != "${sha}" ]]; then
            url="$(source_url "${src}" "${path}")"
            log "fetching ${out}"
            curl -fsSL --retry 3 -o "${CACHE}/${sha}.part" "${url}"
            [[ "$(sha_of "${CACHE}/${sha}.part")" == "${sha}" ]] || die "sha256 mismatch for ${out} (${url})"
            mv "${CACHE}/${sha}.part" "${CACHE}/${sha}"
        fi
    done < <(tail -n +2 "${MANIFEST}")
}

build() {
    local dir="$1" out sha src path got
    while IFS=$'\t' read -r out sha src path; do
        cp "${CACHE}/${sha}" "${dir}/${out}"
    done < <(tail -n +2 "${MANIFEST}")

    # Structural checks: 1,000 samples (IDs 1a1..1a1000) in every per-sample table.
    local f n
    for f in pheno_1000samples.txt_withdosages_withBothTraitTypes.csv \
             pheno_1000samples.txt_withdosages_withBothTraitTypes.complete.csv \
             pheno_1000samples_with_exposures.csv pheno_1000samples_POP2_binary_all_missing.csv \
             pheno_1000samples_survival_with_binary.txt pheno_1000samples_survival_with_quant.txt; do
        n="$(tail -n +2 "${dir}/${f}" | wc -l)"
        [[ "${n}" -eq 1000 ]] || die "${f}: ${n} rows, expected 1000"
    done

    # Every output must match the manifest, and nothing else may be in the directory.
    while IFS=$'\t' read -r out sha src path; do
        [[ -f "${dir}/${out}" ]] || die "missing ${out}"
        got="$(sha_of "${dir}/${out}")"
        [[ "${got}" == "${sha}" ]] || die "${out}: sha256 ${got}, manifest says ${sha}"
    done < <(tail -n +2 "${MANIFEST}")
    [[ "$(find "${dir}" -type f | wc -l)" -eq "$(tail -n +2 "${MANIFEST}" | wc -l)" ]] \
        || die "out/ holds files that are not in manifest.tsv"

    (cd "${dir}" && find . -type f ! -name SHA256SUMS -printf '%P\n' | sort | xargs -d '\n' sha256sum) > "${dir}/SHA256SUMS"
}

case "${MODE}" in
    build)
        fetch
        rm -rf "${HERE}/out"
        mkdir -p "${HERE}/out"
        build "${HERE}/out"
        log "wrote ${HERE}/out ($(du -sh "${HERE}/out" | cut -f1))"
        if [[ -f "${HERE}/SHA256SUMS" ]]; then
            diff "${HERE}/SHA256SUMS" "${HERE}/out/SHA256SUMS" && log "matches committed SHA256SUMS"
        fi
        ;;
    --verify)
        [[ -s "${HERE}/SHA256SUMS" ]] || die "no committed SHA256SUMS to verify against"
        fetch
        tmp="$(mktemp -d)"
        trap 'rm -rf "${tmp}"' EXIT
        build "${tmp}"
        diff "${HERE}/SHA256SUMS" "${tmp}/SHA256SUMS"
        log "verify OK: rebuild matches SHA256SUMS"
        ;;
    *) echo "usage: $0 [--verify]" >&2; exit 2 ;;
esac
