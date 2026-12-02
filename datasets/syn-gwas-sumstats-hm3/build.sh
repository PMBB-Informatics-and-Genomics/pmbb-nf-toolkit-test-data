#!/usr/bin/env bash
# SYN_GWAS_SUMSTATS_HM3: simulated sumstats on the HapMap3 SNPs of the region panel, in the legacy
# geno_pheno_workbench layout read by GWAMA_META and PRScsx test configs
# ({COHORT}.{bin,quant}_PHENO{1,2}.sumstats.sim.txt.gz). BUILD_PLAN step 5.
#
# Same simulation engine, seed and true effects as CORE_SIM_SUMSTATS_PANEL
# (datasets/core-sim-sumstats-panel/scripts/): cohorts EUR/AFR/EAS are the core files restricted to
# HapMap3 SNPs (identical z), and POP1/POP2/POP3 are extra independent cohorts (EUR/AFR/EAS LD).
#
#   build.sh            build into out/ (removes any old out/ first)
#   build.sh --verify   build into a temp dir and compare against the committed SHA256SUMS
#
# Output (out/, published as release syn-gwas-sumstats-hm3-v<N>):
#   {AFR,EAS,EUR,POP1,POP2,POP3}.{bin_PHENO1,bin_PHENO2,quant_PHENO1,quant_PHENO2}.sumstats.sim.txt.gz
#   syn_gwas_sumstats_hm3.manifest.tsv, .truth_*.tsv(.gz), SHA256SUMS
set -euo pipefail
export LC_ALL=C

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=SCRIPTDIR/../core-sim-sumstats-panel/scripts/common.sh
source "${HERE}/../core-sim-sumstats-panel/scripts/common.sh"
P="syn_gwas_sumstats_hm3"
MODE="${1:-build}"

build() {
    local out="$1" w
    w="$(mktemp -d)"
    ensure_sim_inputs "${w}"
    sim_log "simulating (hm3 mode)"
    run_sim "${w}" hm3 "${out}" "${P}"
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
