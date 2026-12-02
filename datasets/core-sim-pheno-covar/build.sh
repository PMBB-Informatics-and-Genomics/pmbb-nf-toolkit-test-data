#!/usr/bin/env bash
# CORE_SIM_PHENO_COVAR: simulated phenotypes, covariates and exposures for the 500 core-fixture
# samples, with planted causal variants in the region panel. BUILD_PLAN step 4; decision in
# docs/DECISIONS.md ("Simulated phenotypes").
#
#   build.sh            build into out/ (removes any old out/ first)
#   build.sh --verify   build into a temp dir and compare against the committed SHA256SUMS
#
# Needs the nftk-test-data conda env (datasets/_common/environment.yml) on PATH.
# Inputs:
#   - core genotype fixture core_1kg_hg38_panel.{pgen,pvar,psam}: taken from
#     datasets/core-1kg-hg38-panel-geno/out/ if built, else downloaded from release
#     core-1kg-hg38-panel-geno-v1 (gh); always checked against that dataset's committed SHA256SUMS
#   - Ensembl 113 GTF (LDLR canonical CDS): datasets/_common/cache/panel/ if present, else streamed
#   - datasets/_common/{samples.tsv,regions.bed,backbone_chr22_hm3.bed}
#
# Output (out/, published as release core-sim-pheno-covar-v<N>):
#   core_sim_pheno_covar.csv           IID, SEX, AGE, PC1-10, phenotypes, exposures (data_csv)
#   core_sim_pheno_covar.columns.tsv   data dictionary
#   truth.tsv                          planted effects, effect allele frequencies, model parameters
#   sex_specific_phenos.txt            sex_specific_pheno_file (y_binary_female)
#   core_sim_pheno_covar.manifest.tsv  counts + association check (also committed as manifest.tsv)
#   SHA256SUMS
set -euo pipefail
export LC_ALL=C

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
COMMON="$(cd "${HERE}/../_common" && pwd)"
GENO_DS="$(cd "${HERE}/../core-1kg-hg38-panel-geno" && pwd)"
CACHE="${COMMON}/cache/core-sim-pheno-covar"
SAMPLES_TSV="${COMMON}/samples.tsv"
REGIONS_BED="${COMMON}/regions.bed"
BACKBONE_BED="${COMMON}/backbone_chr22_hm3.bed"
P="core_sim_pheno_covar"
G="core_1kg_hg38_panel"
MODE="${1:-build}"

# ---- pinned inputs ------------------------------------------------------------------------
GENO_RELEASE="core-1kg-hg38-panel-geno-v1"
GENO_REPO="PMBB-Informatics-and-Genomics/pmbb-nf-toolkit-test-data"
ENSEMBL_GTF_URL="https://ftp.ensembl.org/pub/release-113/gtf/homo_sapiens/Homo_sapiens.GRCh38.113.gtf.gz"
GTF_CACHE="${COMMON}/cache/panel/Homo_sapiens.GRCh38.113.gtf.gz"
# ---- parameters (DECISIONS.md) -------------------------------------------------------------
LDLR_PAD=10          # CDS +/- 10 bp (catches splice-region variants)
LDLR_MAX_MAC=9       # rare = minor allele count <= 9 of 1,000 (MAF < 1%)
PCA_MIN_MAF=0.05
PCA_PRUNE=(500kb 0.2)
N_PCS=10
SINGLE_CAUSAL=(chr19:44908684:T:C chr19:44908822:C:T chr10:112998590:C:T chr22:43928847:C:G chr22:36265860:A:G)
PLINK2=(plink2 --threads 1 --memory 2000 --output-chr chrM)

log() { printf '[core-sim-pheno-covar] %s\n' "$*" >&2; }

ensure_inputs() {
    mkdir -p "${CACHE}"
    local ext dir="${GENO_DS}/out"
    for ext in pgen pvar psam; do
        [[ -s "${dir}/${G}.${ext}" ]] || dir=""
        [[ -n "${dir}" ]] || break
    done
    if [[ -z "${dir}" ]]; then
        dir="${CACHE}/geno"
        mkdir -p "${dir}"
        for ext in pgen pvar psam; do
            if [[ ! -s "${dir}/${G}.${ext}" ]]; then
                log "downloading ${G}.${ext} from release ${GENO_RELEASE}"
                gh release download "${GENO_RELEASE}" --repo "${GENO_REPO}" --dir "${dir}" \
                    --pattern "${G}.${ext}" --clobber
            fi
        done
    fi
    for ext in pgen pvar psam; do
        grep -F "  ${G}.${ext}" "${GENO_DS}/SHA256SUMS" | (cd "${dir}" && sha256sum -c --quiet -) \
            || { log "${G}.${ext} does not match ${GENO_DS}/SHA256SUMS"; exit 1; }
    done
    GENO="${dir}/${G}"

    if [[ ! -s "${CACHE}/ldlr_canonical_cds.bed" ]]; then
        log "extracting LDLR canonical CDS from the Ensembl 113 GTF"
        local src=(cat "${GTF_CACHE}")
        [[ -s "${GTF_CACHE}" ]] || src=(curl -fsSL --retry 3 "${ENSEMBL_GTF_URL}")
        "${src[@]}" | gzip -dc \
            | awk -F'\t' -v OFS='\t' '$1=="19" && $3=="CDS" && $9 ~ /gene_name "LDLR";/ && $9 ~ /tag "Ensembl_canonical"/ {print "chr"$1, $4-1, $5}' \
            | sort -k2,2n > "${CACHE}/ldlr_canonical_cds.bed.part"
        mv "${CACHE}/ldlr_canonical_cds.bed.part" "${CACHE}/ldlr_canonical_cds.bed"
    fi
    [[ "$(wc -l < "${CACHE}/ldlr_canonical_cds.bed")" -eq 18 ]] \
        || { log "expected 18 LDLR canonical CDS exons (ENST00000558518)"; exit 1; }
}

build() {
    local out="$1" w="$1/tmp"
    mkdir -p "${w}"

    # -- LDLR rare burden variants: canonical CDS +/- 10 bp, MAC <= 9 --------------------------
    awk -F'\t' -v OFS='\t' -v p="${LDLR_PAD}" '{print $1, $2-p, $3+p}' "${CACHE}/ldlr_canonical_cds.bed" > "${w}/ldlr.bed"
    "${PLINK2[@]}" --pfile "${GENO}" --extract bed0 "${w}/ldlr.bed" --max-mac "${LDLR_MAX_MAC}" \
        --write-snplist --out "${w}/ldlr" > /dev/null
    sort -t: -k2,2n "${w}/ldlr.snplist" > "${w}/ldlr_burden_ids.txt"
    [[ -s "${w}/ldlr_burden_ids.txt" ]] || { log "no rare LDLR variants"; exit 1; }

    # -- PCs: chr22 backbone SNPs outside R6/R7, MAF >= 0.05, LD-pruned ------------------------
    awk -F'\t' -v OFS='\t' '$1=="chr22" {print $1, $2, $3}' "${BACKBONE_BED}" > "${w}/backbone.bed"
    awk -F'\t' -v OFS='\t' '$1=="chr22" {print $1, $2, $3, $4}' "${REGIONS_BED}" > "${w}/chr22_regions.bed"
    "${PLINK2[@]}" --pfile "${GENO}" --extract bed0 "${w}/backbone.bed" --exclude bed0 "${w}/chr22_regions.bed" \
        --snps-only --maf "${PCA_MIN_MAF}" --indep-pairwise "${PCA_PRUNE[@]}" --out "${w}/prune" > /dev/null
    "${PLINK2[@]}" --pfile "${GENO}" --extract "${w}/prune.prune.in" --pca "${N_PCS}" --out "${w}/pca" > /dev/null

    # -- causal genotypes (ALT counts) ----------------------------------------------------------
    { printf '%s\n' "${SINGLE_CAUSAL[@]}"; cat "${w}/ldlr_burden_ids.txt"; } > "${w}/causal_ids.txt"
    "${PLINK2[@]}" --pfile "${GENO}" --extract "${w}/causal_ids.txt" --export A --out "${w}/causal" > /dev/null
    [[ "$(head -1 "${w}/causal.raw" | wc -w)" -eq $((6 + $(wc -l < "${w}/causal_ids.txt"))) ]] \
        || { log "not every causal variant is in the genotype fixture"; exit 1; }

    # -- simulate ---------------------------------------------------------------------------------
    python3 -I "${HERE}/simulate.py" "${SAMPLES_TSV}" "${w}/pca.eigenvec" "${w}/causal.raw" \
        "${w}/ldlr_burden_ids.txt" "${out}" "${w}"

    # -- association check: the planted single variants must come out (plink2 --glm) -------------
    printf '%s\n' "${SINGLE_CAUSAL[@]}" > "${w}/single_ids.txt"
    "${PLINK2[@]}" --pfile "${GENO}" --extract "${w}/single_ids.txt" \
        --pheno "${w}/check.pheno" --covar "${w}/check.covar" --covar-variance-standardize \
        --glm hide-covar firth-fallback cols=+a1freq --out "${w}/check" > /dev/null

    write_manifest "${out}" "${w}"
    rm -rf "${w}"
    (cd "${out}" && find . -type f ! -name SHA256SUMS -printf '%P\n' | sort | xargs -d '\n' sha256sum) > "${out}/SHA256SUMS"
}

# glm_row <file> <variant id>: "<beta or OR for the ALT allele> <p>" for the ADD test
glm_row() {
    awk -F'\t' -v id="$2" 'NR==1 { for (i=1; i<=NF; i++) c[$i]=i; next }
        $c["ID"]==id && $c["TEST"]=="ADD" {
            n = split(id, a, ":"); flip = ($c["A1"] != a[n])
            if ("BETA" in c) e = sprintf("beta=%.3f", flip ? -$c["BETA"] : $c["BETA"])
            else e = sprintf("OR=%.3f", flip ? 1 / $c["OR"] : $c["OR"])
            printf "%s p=%.2e\n", e, $c["P"] }' "$1"
}

write_manifest() {
    local out="$1" w="$2" pheno id
    {
        printf 'key\tvalue\n'
        printf 'samples\t%s\n' "$(tail -n +2 "${out}/${P}.csv" | wc -l)"
        printf 'columns\t%s\n' "$(head -1 "${out}/${P}.csv" | tr ',' '\n' | wc -l)"
        printf 'pca.variants\t%s\n' "$(wc -l < "${w}/prune.prune.in")"
        printf 'pca.eigenval.1_3\t%s\n' "$(head -3 "${w}/pca.eigenval" | paste -sd, -)"
        printf 'ldlr_burden.variants\t%s\n' "$(wc -l < "${w}/ldlr_burden_ids.txt")"
        cat "${w}/summary.tsv"
        cat "${w}/check.burden.tsv"
        # planted trait/variant pairs, plus one null pair: ALT-allele beta (linear) or OR (logistic), p
        while read -r pheno id; do
            local f
            f="$(ls "${w}/check.${pheno}.glm."*)"
            printf 'check.%s.%s\t%s\n' "${pheno}" "${id}" "$(glm_row "${f}" "${id}")"
        done <<'EOF'
y_quant chr19:44908684:T:C
y_quant chr22:43928847:C:G
y_quant chr22:36265860:A:G
y_binary chr10:112998590:C:T
y_binary chr19:44908684:T:C
y_binary_female chr19:44908822:C:T
y_quant_null chr19:44908684:T:C
EOF
        printf 'content_sha256.csv\t%s\n' "$(sha256sum < "${out}/${P}.csv" | cut -d' ' -f1)"
    } > "${out}/${P}.manifest.tsv"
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
