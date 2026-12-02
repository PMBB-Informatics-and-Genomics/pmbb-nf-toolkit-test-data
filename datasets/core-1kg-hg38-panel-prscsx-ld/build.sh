#!/usr/bin/env bash
# CORE_1KG_HG38_PANEL_PRSCSX_LD: a PRS-CSx LD reference in the upstream "1kg" layout, built by us
# from the 1000 Genomes 30x panel genotypes (CORE_1KG_HG38_PANEL_GENO) over HapMap3 SNPs in the
# region panel R1-R7 + the chr22 backbone. It is the CI stand-in for the real PRS-CSx panels
# (REF_PRSCSX_LD_PANELS, instructions only: see ../ref-prscsx-ld-panels/DOWNLOAD.md).
# BUILD_PLAN step 8; decisions in docs/DECISIONS.md and PROVENANCE.md.
#
#   build.sh            build into out/ (removes any old out/ first)
#   build.sh --verify   build into a temp dir and compare against the committed SHA256SUMS
#
# Needs the nftk-test-data conda env (datasets/_common/environment.yml) on PATH.
# Inputs: the core genotype fixture (../core-1kg-hg38-panel-geno/out/, built by its build.sh if
# missing), the shared 1000G subset (for the CM genetic-map column) and HapMap 3.3 hg38 sites.
#
# Output (out/, published as release core-1kg-hg38-panel-prscsx-ld-v<N>):
#   snpinfo_mult_1kg_hm3       PRS-CSx multi-population SNP info (put it in --ref_dir)
#   ldblk_1kg_<pop>.tar.gz     extracts to ldblk_1kg_<pop>/{ldblk_1kg_chr{1,2,10,19,22}.hdf5,snpinfo_1kg_hm3}
#   prscsx_ld.blocks.tsv       LD block boundaries
#   prscsx_ld.manifest.tsv     counts
#   SHA256SUMS
set -euo pipefail
export LC_ALL=C

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
COMMON="$(cd "${HERE}/../_common" && pwd)"
CORE_DIR="$(cd "${HERE}/../core-1kg-hg38-panel-geno" && pwd)"
CORE="${CORE_DIR}/out/core_1kg_hg38_panel"
SRC_VCF="${COMMON}/cache/1kg_panel/1kGP_30x_panel500.vcf.gz"
CACHE="${COMMON}/cache/prscsx"
HAPMAP22="${COMMON}/cache/panel/hapmap_3.3.hg38.chr22.vcf.gz"
HAPMAP_REG="${CACHE}/hapmap_3.3.hg38.regions_nochr22.vcf.gz"
REGIONS_BED="${COMMON}/regions.bed"
BACKBONE_BED="${COMMON}/backbone_chr22_hm3.bed"
SAMPLES_TSV="${COMMON}/samples.tsv"
MODE="${1:-build}"

# ---- pinned source (same file as build_panel.sh / core-1kg-hg38-panel-geno) ----------------
HAPMAP_URL="https://storage.googleapis.com/gcp-public-data--broad-references/hg38/v0/hapmap_3.3.hg38.vcf.gz"
# ---- parameters (DECISIONS.md) --------------------------------------------------------------
POPS="AFR,AMR,EAS,EUR,SAS"
MIN_MAC=2       # per population: minor allele count >= 2 of 200 alleles (MAF >= 0.01)
MIN_BLOCK=50    # LD block size range (SNPs); cut at the largest cM gap
MAX_BLOCK=100

log() { printf '[core-1kg-hg38-panel-prscsx-ld] %s\n' "$*" >&2; }

ensure_inputs() {
    if [[ ! -s "${CORE}.pgen" ]]; then
        log "core genotype fixture missing; running ../core-1kg-hg38-panel-geno/build.sh"
        "${CORE_DIR}/build.sh"
    fi
    if [[ ! -s "${SRC_VCF}" ]]; then
        log "shared 1000G subset missing; running _common/fetch_1kg_panel.sh"
        "${COMMON}/fetch_1kg_panel.sh"
    fi
    if [[ ! -s "${HAPMAP22}" ]]; then
        log "fetching HapMap 3.3 hg38 chr22 (remote tabix)"
        mkdir -p "$(dirname "${HAPMAP22}")"
        (cd "$(dirname "${HAPMAP22}")" &&
            bcftools view --no-version -r chr22 -Oz -o "${HAPMAP22}.part" "${HAPMAP_URL}")
        mv "${HAPMAP22}.part" "${HAPMAP22}"
        tabix -f -p vcf "${HAPMAP22}"
    fi
    if [[ ! -s "${HAPMAP_REG}" ]]; then
        log "fetching HapMap 3.3 hg38 sites in R1-R5 (remote tabix)"
        mkdir -p "${CACHE}"
        awk -F'\t' '$1!="chr22" {print $1"\t"$2+1"\t"$3}' "${REGIONS_BED}" > "${CACHE}/regions_nochr22.txt"
        (cd "${CACHE}" &&
            bcftools view --no-version -R regions_nochr22.txt -Oz -o "${HAPMAP_REG}.part" "${HAPMAP_URL}")
        mv "${HAPMAP_REG}.part" "${HAPMAP_REG}"
        tabix -f -p vcf "${HAPMAP_REG}"
    fi
}

build() {
    local out="$1" w="$1/tmp"
    mkdir -p "${w}"

    # -- SNP set: HapMap 3.3 biallelic PASS SNPs with an rsID, inside R1-R7 or on the chr22
    #    backbone, whose chr:pos:ref:alt is a core-fixture variant. Positions or rsIDs that
    #    occur more than once are dropped.
    awk -F'\t' '{print $1"\t"$2+1"\t"$3}' "${REGIONS_BED}" > "${w}/regions.txt"
    awk -F'\t' '{print $1"\t"$3}' "${BACKBONE_BED}" > "${w}/backbone.txt"
    {
        bcftools view -f PASS -m2 -M2 -v snps -R "${w}/regions.txt" --regions-overlap pos "${HAPMAP_REG}"
        bcftools view -f PASS -m2 -M2 -v snps -H -R "${w}/regions.txt" --regions-overlap pos "${HAPMAP22}"
        bcftools view -f PASS -m2 -M2 -v snps -H -T "${w}/backbone.txt" "${HAPMAP22}"
    } | grep -v '^#' | awk -F'\t' '$3 ~ /^rs[0-9]+$/ {print $1":"$2":"$4":"$5"\t"$3}' \
        | sort -u > "${w}/hapmap.tsv"
    # core bim: chr, ID, cM, pos, ALT, REF
    awk -F'\t' '{print $2"\t"$1"\t"$4"\t"$6"\t"$5}' "${CORE}.bim" | sort -k1,1 > "${w}/core.tsv"
    # 1000G genetic-map position (INFO/CM) for every panel record, keyed chr:pos:ref:alt
    bcftools query -f '%CHROM:%POS:%REF:%ALT\t%INFO/CM\n' "${SRC_VCF}" | sort -k1,1 -u > "${w}/cm.tsv"
    join -t $'\t' "${w}/hapmap.tsv" "${w}/core.tsv" | join -t $'\t' - "${w}/cm.tsv" > "${w}/joined.tsv"
    # joined: VID rsID chr pos ref alt cm -> drop duplicated positions / rsIDs, label segments
    awk -F'\t' 'NR==FNR {s[NR]=$1; b[NR]=$2; e[NR]=$3; id[NR]=$4; nr=NR; next}
        { seg="BB"; for (i=1;i<=nr;i++) if ($3==s[i] && $4>b[i] && $4<=e[i]) seg=id[i]
          c=$3; sub(/^chr/, "", c); print c"\t"$2"\t"$4"\t"$5"\t"$6"\t"$1"\t"seg"\t"$7 }' \
        "${REGIONS_BED}" "${w}/joined.tsv" \
        | sort -t $'\t' -k1,1n -k3,3n -k2,2 > "${w}/snps_all.tsv"
    awk -F'\t' 'NR==FNR {p[$1":"$3]++; r[$2]++; next} p[$1":"$3]==1 && r[$2]==1' \
        "${w}/snps_all.tsv" "${w}/snps_all.tsv" \
        | { printf 'CHR\tSNP\tBP\tREF\tALT\tVID\tSEG\tCM\n'; cat; } > "${w}/snps.tsv"
    log "candidate SNPs: $(($(wc -l < "${w}/snps.tsv") - 1))"

    # -- genotypes (ALT counts after conversion in the script) -------------------------------
    tail -n +2 "${w}/snps.tsv" | cut -f6 > "${w}/vids.txt"
    plink2 --threads 1 --memory 2000 --pfile "${CORE}" --extract "${w}/vids.txt" \
        --export A-transpose --out "${w}/geno" > /dev/null

    # -- LD blocks, snpinfo files --------------------------------------------------------------
    log "LD blocks"
    python3 -I "${HERE}/scripts/make_prscsx_ld.py" "${w}/snps.tsv" "${w}/geno.traw" "${SAMPLES_TSV}" \
        "${w}/ref" --pops "${POPS}" --min-mac "${MIN_MAC}" --min-block "${MIN_BLOCK}" --max-block "${MAX_BLOCK}"

    local pop
    cp "${w}/ref/snpinfo_mult_1kg_hm3" "${out}/snpinfo_mult_1kg_hm3"
    for pop in ${POPS//,/ }; do
        pop="${pop,,}"
        tar --sort=name --mtime='@0' --owner=0 --group=0 --numeric-owner --format=gnu \
            -C "${w}/ref" -cf - "ldblk_1kg_${pop}" | bgzip -c > "${out}/ldblk_1kg_${pop}.tar.gz"
    done
    cp "${w}/ref/blocks.tsv" "${out}/prscsx_ld.blocks.tsv"
    write_manifest "${out}" "${w}"
    rm -rf "${w}"
    (cd "${out}" && find . -type f ! -name SHA256SUMS -printf '%P\n' | sort | xargs -d '\n' sha256sum) > "${out}/SHA256SUMS"
}

write_manifest() {
    local out="$1" w="$2" chrom id
    {
        printf 'key\tvalue\n'
        printf 'candidate_snps\t%s\n' "$(($(wc -l < "${w}/snps.tsv") - 1))"
        cat "${w}/ref/stats.tsv"
        for chrom in 1 2 10 19 22; do
            printf 'snps.chr%s\t%s\n' "${chrom}" "$(awk -F'\t' -v c="${chrom}" 'NR>1 && $1==c' "${out}/snpinfo_mult_1kg_hm3" | wc -l)"
        done
        for id in $(cut -f4 "${REGIONS_BED}") BB; do
            printf 'blocks.%s\t%s\n' "${id}" "$(awk -F'\t' -v s="${id}" 'NR>1 && $3==s' "${out}/prscsx_ld.blocks.tsv" | wc -l)"
        done
    } > "${out}/prscsx_ld.manifest.tsv"
}

case "${MODE}" in
    build)
        ensure_inputs
        rm -rf "${HERE}/out"
        mkdir -p "${HERE}/out"
        build "${HERE}/out"
        cp "${HERE}/out/prscsx_ld.manifest.tsv" "${HERE}/manifest.tsv"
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
