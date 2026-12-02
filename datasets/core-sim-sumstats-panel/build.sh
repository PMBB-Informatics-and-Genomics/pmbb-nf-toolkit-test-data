#!/usr/bin/env bash
# CORE_SIM_SUMSTATS_PANEL: simulated GWAS summary statistics (GWAS-SSF, I/O standard v0) for
# 4 traits x 3 ancestries (EUR, AFR, EAS), simulated from the core genotype fixture's LD with
# known h2, rg, planted variants and a causal (MR) effect. BUILD_PLAN step 5.
#
#   build.sh            build into out/ (removes any old out/ first)
#   build.sh --verify   build into a temp dir and compare against the committed SHA256SUMS
#
# Needs the nftk-test-data conda env (datasets/_common/environment.yml) on PATH.
# Inputs: release core-1kg-hg38-panel-geno-v1 (bed/bim/fam; the local build in
# ../core-1kg-hg38-panel-geno/out is used if its checksums match) and the HapMap 3.3 hg38 VCF
# (remote tabix, for rsIDs). Model and parameters: scripts/simulate_sumstats.py, PROVENANCE.md.
#
# Output (out/, published as release core-sim-sumstats-panel-v<N>), prefix core_sim_sumstats_panel:
#   .{EUR,AFR,EAS}.{qt1,qt2,bt1,bt2}.tsv.gz   GWAS-SSF sumstats (bgzip)
#   .manifest.tsv                              one row per file: cohort, ancestry, trait, N, n_cases, ...
#   .truth_params.tsv .truth_traits.tsv .truth_rg.tsv .truth_planted.tsv .truth_effects.tsv.gz
#   SHA256SUMS
set -euo pipefail
export LC_ALL=C

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=SCRIPTDIR/scripts/common.sh
source "${HERE}/scripts/common.sh"
P="core_sim_sumstats_panel"
MODE="${1:-build}"

build() {
    local out="$1" w
    w="$(mktemp -d)"
    ensure_sim_inputs "${w}"
    sim_log "simulating (core mode)"
    run_sim "${w}" core "${out}" "${P}"
    rm -rf "${w}"
    write_sha256sums "${out}"
}

case "${MODE}" in
    build)
        rm -rf "${HERE}/out"
        mkdir -p "${HERE}/out"
        build "${HERE}/out"
        cp "${HERE}/out/${P}.manifest.tsv" "${HERE}/manifest.tsv"
        sim_log "wrote ${HERE}/out ($(du -sh "${HERE}/out" | cut -f1))"
        if [[ -f "${HERE}/SHA256SUMS" ]]; then
            diff "${HERE}/SHA256SUMS" "${HERE}/out/SHA256SUMS" && sim_log "matches committed SHA256SUMS"
        fi
        ;;
    --verify)
        [[ -s "${HERE}/SHA256SUMS" ]] || { sim_log "no committed SHA256SUMS to verify against"; exit 1; }
        tmp="$(mktemp -d)"
        trap 'rm -rf "${tmp}"' EXIT
        build "${tmp}"
        diff "${HERE}/SHA256SUMS" "${tmp}/SHA256SUMS"
        sim_log "verify OK: rebuild matches SHA256SUMS"
        ;;
    *) echo "usage: $0 [--verify]" >&2; exit 2 ;;
esac
