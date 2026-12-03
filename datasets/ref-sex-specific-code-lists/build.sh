#!/usr/bin/env bash
# REF_SEX_SPECIFIC_CODE_LISTS: sex-specific phecode 1.2, phecodeX, ICD-10-CM and ICD-9-CM code
# lists. BUILD_PLAN step 11; see PROVENANCE.md and the decision entry in docs/DECISIONS.md.
#
#   build.sh            build into out/ (removes any old out/ first)
#   build.sh --verify   build into a temp dir and compare against the committed SHA256SUMS
#
# Needs the nftk-test-data conda env (datasets/_common/environment.yml) on PATH
# (curl, python3 with pyyaml and pyreadr).
#
# One source of truth: the phenotyping pipeline's community/sex_specific/*.yaml (public repo,
# pinned commit), copied unchanged. scripts/make_lists.py expands their glob keys against each
# vocabulary's full code set into plain lists for the SAIGE family / Plink_2.0_GWAS
# `sex_specific_pheno_file`. The code sets are read at build time only; none is published.
set -euo pipefail
export LC_ALL=C

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
COMMON="$(cd "${HERE}/../_common" && pwd)"
CACHE="${COMMON}/cache/sex-specific-code-lists"
MODE="${1:-build}"
NAME="ref-sex-specific-code-lists"

RAW="https://raw.githubusercontent.com"
PHENO_REPO="${RAW}/PMBB-Informatics-and-Genomics/pmbb-nf-toolkit-phenotyping/8bbec64932ec2a32c9c20d7045d7c3da640cc6ee/community/sex_specific"
PHECODEX="${RAW}/PheWAS/PhecodeX/6c5c6f787651c06351fe5a7c558a0a05c7a2f8a7"
PHEWAS="${RAW}/PheWAS/PheWAS/eae96fa5ed3f42e6dc5d22fad09fd7734f0df48f"
ICD10_ZIP_URL="https://www.cms.gov/files/zip/2025-code-descriptions-tabular-order.zip"
ICD9_ZIP_URL="https://www.cms.gov/medicare/coding/icd9providerdiagnosticcodes/downloads/icd-9-cm-v32-master-descriptions.zip"

# cache name | sha256 | url   (YAMLs are published; the rest are build-time inputs only)
SOURCES=(
    "icd9.yaml|aa6f967289279e9e4ed3200457f69b161a8e7221fa5bcae8d3d76fe4d3367d1e|${PHENO_REPO}/icd9.yaml"
    "icd10.yaml|4a955aa9f0018bf74761362f667dda4299640796c5c0c8c586af0a6cea637313|${PHENO_REPO}/icd10.yaml"
    "phecode12.yaml|f230e51dae4e8f220eff5217d2dc4f0866d99df1ecfd24263cc93c481aed5646|${PHENO_REPO}/phecode12.yaml"
    "phecodeX.yaml|7371ede2ff043f6be8272606f2545084ab519b3b952e55ace83179271a79078f|${PHENO_REPO}/phecodeX.yaml"
    "phecodeX_R_sex.csv|9f11b0029bccaa428d10abecd28658e7a3216cc77cafc37a244941be3c90700b|${PHECODEX}/phecodeX_R_sex.csv"
    "sex_restriction.RData|05eef9e7d700e5cef8d271a7dcaaa61088505ac16683f0b7b830ea0e90e63736|${PHEWAS}/data/sex_restriction.RData"
)
# The CMS zips may be repackaged, so pin the member we read, not the zip.
# cache name | zip url | member | sha256 of member
ZIPPED=(
    "icd10cm_order_2025.txt|${ICD10_ZIP_URL}|icd10cm_order_2025.txt|88ec3c01a58a2d4ee14b670550197b437a2cfbb7a1097fad0848e0e2690f9b13"
    "CMS32_DESC_LONG_DX.txt|${ICD9_ZIP_URL}|CMS32_DESC_LONG_DX.txt|37fee8081daddd6344005890bfeb2d77b18a67e68ce4ed1c1797964b5f554ee9"
)

log() { printf '[%s] %s\n' "${NAME}" "$*" >&2; }
die() { log "ERROR: $*"; exit 1; }
sha_of() { sha256sum < "$1" | cut -d' ' -f1; }
ok() { [[ -s "$1" ]] && [[ "$(sha_of "$1")" == "$2" ]]; }

fetch() {
    mkdir -p "${CACHE}/src"
    local entry name sha url member zip
    for entry in "${SOURCES[@]}"; do
        IFS='|' read -r name sha url <<< "${entry}"
        ok "${CACHE}/src/${name}" "${sha}" && continue
        log "fetching ${name}"
        curl -fsSL --retry 3 -o "${CACHE}/src/${name}.part" "${url}"
        ok "${CACHE}/src/${name}.part" "${sha}" || die "sha256 mismatch for ${name} (${url})"
        mv "${CACHE}/src/${name}.part" "${CACHE}/src/${name}"
    done
    for entry in "${ZIPPED[@]}"; do
        IFS='|' read -r name url member sha <<< "${entry}"
        ok "${CACHE}/src/${name}" "${sha}" && continue
        log "fetching ${name} (from ${url##*/})"
        zip="${CACHE}/src/${name}.zip"
        curl -fsSL --retry 3 -A 'Mozilla/5.0' -o "${zip}" "${url}"
        python3 -I -c 'import sys, zipfile; sys.stdout.buffer.write(zipfile.ZipFile(sys.argv[1]).read(sys.argv[2]))' \
            "${zip}" "${member}" > "${CACHE}/src/${name}.part"
        rm -f "${zip}"
        ok "${CACHE}/src/${name}.part" "${sha}" || die "sha256 mismatch for ${member} in ${url}"
        mv "${CACHE}/src/${name}.part" "${CACHE}/src/${name}"
    done
}

build() {
    local dir="$1" v
    for v in icd9 icd10 phecode12 phecodeX; do
        cp "${CACHE}/src/${v}.yaml" "${dir}/sex_specific_${v}.yaml"
    done
    python3 -I "${HERE}/scripts/make_lists.py" "${dir}" "${CACHE}/src" \
        "${CACHE}/src/phecodeX_R_sex.csv" "${CACHE}/src/sex_restriction.RData" \
        "${CACHE}/src/icd10cm_order_2025.txt" "${CACHE}/src/CMS32_DESC_LONG_DX.txt"
    [[ "$(find "${dir}" -type f | wc -l)" -eq 12 ]] || die "expected 12 output files"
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
