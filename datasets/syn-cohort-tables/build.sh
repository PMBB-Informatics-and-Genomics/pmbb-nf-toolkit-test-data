#!/usr/bin/env bash
# SYN_COHORT_TABLES: cohort membership (0/1), related-sample and random-sample lists.
# BUILD_PLAN step 4; decision in docs/DECISIONS.md ("Cohort tables").
#
#   build.sh            build into out/ (removes any old out/ first)
#   build.sh --verify   build into a temp dir and compare against the committed SHA256SUMS
#
# Needs the nftk-test-data conda env (datasets/_common/environment.yml) on PATH.
#
# Two parts, one release (syn-cohort-tables-v<N>):
#   kg_panel.*       new: for the 500 core-fixture samples (datasets/_common/samples.tsv), made by
#                    make_kg_cohorts.py (seeded hash, no randomness from a library)
#   saige_extdata.*  existing: the POP1-3 tables and sample lists the SAIGE-extdata-based pipeline
#                    tests use today (IDs 1a1..), copied byte-for-byte from the public pipeline
#                    repos at pinned commits and checked against pinned sha256 values
set -euo pipefail
export LC_ALL=C

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
COMMON="$(cd "${HERE}/../_common" && pwd)"
CACHE="${COMMON}/cache/syn-cohort-tables"
SAMPLES_TSV="${COMMON}/samples.tsv"
MODE="${1:-build}"

# ---- pinned upstream copies of the existing tables -----------------------------------------
RAW="https://raw.githubusercontent.com/PMBB-Informatics-and-Genomics"
PLINK_GWAS="${RAW}/pmbb-nf-toolkit-plink-2.0-gwas/3fb77ea3bf32f4a3d10e92ec310a224db323f30c/test_data/test_config_bfile_no_annot_with_relateds/Input"
SAIGE_FAMILY="${RAW}/pmbb-nf-toolkit-saige-family/b4d489187efe2f7235e80e19e0a4d5b2483ae7e4/test_data/SGATE/test_config_plink_with_survival_and_quant_with_GRM/Input"
PLINK2_SCORE="${RAW}/pmbb-nf-toolkit-plink2-score/656ffb1e6fd3e79cd018119bdfe00c08333a0a21/test_data/test_config_basic_tests/Input"
COHORTS_CSV="pheno_1000samples.txt_withdosages_withBothTraitTypes.COHORTS.csv"
# out name | sha256 | url
LEGACY=(
    "saige_extdata.cohorts.csv|ba36d12f9d0d09fa6c3cffc5b421112f9728cfb11eb633b0ba546a7e2497b336|${PLINK_GWAS}/${COHORTS_CSV}"
    "saige_extdata.cohorts.IND_ID.csv|f5504e6525f760961794e8400af57e88913dff25dd6177d675d50db9dba6334f|${SAIGE_FAMILY}/${COHORTS_CSV}"
    "saige_extdata.related_samplelist.txt|0329cfadceecf301af2390ebc27481823a4d0414d131d87e87a0c147dd5669ce|${PLINK_GWAS}/related_samplelist.txt"
    "saige_extdata.random_sample_list.txt|37cdcf40c574e785f981a3a32f1fa942197bf7e4f45ba60764730779eb3e5f58|${PLINK2_SCORE}/genotype_100markers.random_sample_list.txt"
)

log() { printf '[syn-cohort-tables] %s\n' "$*" >&2; }

fetch_legacy() {
    mkdir -p "${CACHE}"
    local entry name sha url
    for entry in "${LEGACY[@]}"; do
        IFS='|' read -r name sha url <<< "${entry}"
        if [[ ! -s "${CACHE}/${name}" ]] || [[ "$(sha256sum < "${CACHE}/${name}" | cut -d' ' -f1)" != "${sha}" ]]; then
            log "fetching ${name}"
            curl -fsSL --retry 3 -o "${CACHE}/${name}.part" "${url}"
            mv "${CACHE}/${name}.part" "${CACHE}/${name}"
        fi
        [[ "$(sha256sum < "${CACHE}/${name}" | cut -d' ' -f1)" == "${sha}" ]] \
            || { log "sha256 mismatch for ${name} (${url})"; exit 1; }
    done
}

build() {
    local out="$1" entry name sha url
    for entry in "${LEGACY[@]}"; do
        IFS='|' read -r name sha url <<< "${entry}"
        cp "${CACHE}/${name}" "${out}/${name}"
    done
    python3 -I "${HERE}/make_kg_cohorts.py" "${SAMPLES_TSV}" "${out}"
    check "${out}"
    (cd "${out}" && find . -type f ! -name SHA256SUMS -printf '%P\n' | sort | xargs -d '\n' sha256sum) > "${out}/SHA256SUMS"
}

# Structural checks on the new tables (the legacy ones are pinned by sha256).
check() {
    local out="$1" n
    n="$(tail -n +2 "${out}/kg_panel.cohorts.csv" | wc -l)"
    [[ "${n}" -eq 500 ]] || { log "cohorts.csv has ${n} rows, expected 500"; exit 1; }
    # every sample: ALL=1, exactly one of ALL_F/ALL_M, exactly one {ANC}_ALL and one {ANC}_{sex}
    awk -F, 'NR>1 { s=0; for (i=2; i<=NF; i++) s+=$i; if ($2!=1 || s!=4) bad++ } END { exit bad>0 }' \
        "${out}/kg_panel.cohorts.csv" || { log "cohorts.csv membership check failed"; exit 1; }
    [[ "$(wc -l < "${out}/kg_panel.related_samplelist.txt")" -eq 10 ]] || { log "related list size"; exit 1; }
    [[ "$(tail -n +2 "${out}/kg_panel.random_sample_list.txt" | wc -l)" -eq 400 ]] || { log "random list size"; exit 1; }
}

case "${MODE}" in
    build)
        fetch_legacy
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
        fetch_legacy
        tmp="$(mktemp -d)"
        trap 'rm -rf "${tmp}"' EXIT
        build "${tmp}"
        diff "${HERE}/SHA256SUMS" "${tmp}/SHA256SUMS"
        log "verify OK: rebuild matches SHA256SUMS"
        ;;
    *) echo "usage: $0 [--verify]" >&2; exit 2 ;;
esac
