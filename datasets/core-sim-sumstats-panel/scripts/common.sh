# shellcheck shell=bash
# Shared by datasets/core-sim-sumstats-panel/build.sh and datasets/syn-gwas-sumstats-hm3/build.sh.
# Sourced, not run. The caller sets `set -euo pipefail` and LC_ALL=C.
#
# ensure_sim_inputs <workdir>
#   Writes into <workdir>:
#     geno.bed/.bim/.fam   core genotype fixture (release core-1kg-hg38-panel-geno-v1), checksum-checked
#     samples.tsv          datasets/_common/samples.tsv
#     hm3_ids.tsv          HapMap 3.3 hg38 biallelic PASS SNPs in the panel: chr:pos:ref:alt <tab> rsID
# run_sim <workdir> <mode core|hm3> <outdir> <prefix>

SIM_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
DATASETS_DIR="$(cd "${SIM_DIR}/.." && pwd)"
COMMON_DIR="${DATASETS_DIR}/_common"
SIM_CACHE="${COMMON_DIR}/cache/core-sim-sumstats-panel"

# ---- pinned inputs -----------------------------------------------------------------------
GENO_TAG="core-1kg-hg38-panel-geno-v1"
GENO_REPO="PMBB-Informatics-and-Genomics/pmbb-nf-toolkit-test-data"
GENO_DIR="${DATASETS_DIR}/core-1kg-hg38-panel-geno"
GENO_PREFIX="core_1kg_hg38_panel"
HAPMAP_URL="https://storage.googleapis.com/gcp-public-data--broad-references/hg38/v0/hapmap_3.3.hg38.vcf.gz"

sim_log() { printf '[sumstats-sim] %s\n' "$*" >&2; }

# Check <dir>/<file> against the core fixture's committed SHA256SUMS.
_geno_ok() {
    local dir="$1" f
    for f in "${GENO_PREFIX}.bed" "${GENO_PREFIX}.bim" "${GENO_PREFIX}.fam"; do
        [[ -s "${dir}/${f}" ]] || return 1
        grep -F "  ${f}" "${GENO_DIR}/SHA256SUMS" | (cd "${dir}" && sha256sum --quiet -c -) > /dev/null 2>&1 || return 1
    done
}

ensure_sim_inputs() {
    local w="$1" src=""
    mkdir -p "${w}" "${SIM_CACHE}"
    # 1. core genotypes: local build of the fixture, else the release, else rebuild the fixture.
    if _geno_ok "${GENO_DIR}/out"; then
        src="${GENO_DIR}/out"
    elif _geno_ok "${SIM_CACHE}/${GENO_TAG}"; then
        src="${SIM_CACHE}/${GENO_TAG}"
    else
        sim_log "downloading ${GENO_TAG} (bed/bim/fam) with gh"
        mkdir -p "${SIM_CACHE}/${GENO_TAG}"
        if gh release download "${GENO_TAG}" --repo "${GENO_REPO}" --clobber -D "${SIM_CACHE}/${GENO_TAG}" \
                -p "${GENO_PREFIX}.bed" -p "${GENO_PREFIX}.bim" -p "${GENO_PREFIX}.fam" \
            && _geno_ok "${SIM_CACHE}/${GENO_TAG}"; then
            src="${SIM_CACHE}/${GENO_TAG}"
        else
            sim_log "release download failed; rebuilding the core fixture with its build.sh"
            "${GENO_DIR}/build.sh"
            _geno_ok "${GENO_DIR}/out" || { sim_log "core fixture does not match its SHA256SUMS"; return 1; }
            src="${GENO_DIR}/out"
        fi
    fi
    local ext
    for ext in bed bim fam; do cp "${src}/${GENO_PREFIX}.${ext}" "${w}/geno.${ext}"; done
    cp "${COMMON_DIR}/samples.tsv" "${w}/samples.tsv"

    # 2. HapMap 3.3 hg38 SNPs in the panel (remote tabix; R1-R5 + all of chr22), for rsIDs.
    local hm="${SIM_CACHE}/hapmap_3.3.hg38.panel.vcf.gz"
    if [[ ! -s "${hm}" ]]; then
        sim_log "fetching HapMap 3.3 hg38 panel slice (remote tabix)"
        local regs
        regs="$(awk -F'\t' '$1!="chr22" {printf "%s%s:%d-%d", (n++?",":""), $1, $2+1, $3}' "${COMMON_DIR}/regions.bed"),chr22"
        (cd "${SIM_CACHE}" && bcftools view --no-version -r "${regs}" -Oz -o "${hm}.part" "${HAPMAP_URL}")
        mv "${hm}.part" "${hm}"
    fi
    bcftools view -f PASS -m2 -M2 -v snps "${hm}" \
        | bcftools query -f '%CHROM:%POS:%REF:%ALT\t%ID\n' | sort -u > "${w}/hm3_ids.tsv"
}

run_sim() {
    local w="$1" mode="$2" out="$3" prefix="$4"
    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONHASHSEED=0 \
        python3 -I "${SIM_DIR}/scripts/simulate_sumstats.py" \
            --bfile "${w}/geno" --samples "${w}/samples.tsv" --hm3 "${w}/hm3_ids.tsv" \
            --regions "${COMMON_DIR}/regions.bed" --mode "${mode}" --out "${w}/sim" --prefix "${prefix}"
    # bgzip every .tsv the simulator marks for compression (deterministic: no names or mtimes)
    local f
    while IFS= read -r f; do
        bgzip -c "${w}/sim/${f}" > "${out}/${f}.gz"
        rm "${w}/sim/${f}"
    done < "${w}/sim/.to_compress"
    rm "${w}/sim/.to_compress"
    find "${w}/sim" -maxdepth 1 -type f -exec mv -t "${out}" {} +
}

write_sha256sums() {
    local out="$1"
    (cd "${out}" && find . -type f ! -name SHA256SUMS -printf '%P\n' | sort | xargs -d '\n' sha256sum) > "${out}/SHA256SUMS"
}
