#!/usr/bin/env bash
# Rebuild the shared region panel and sample list (BUILD_PLAN step 1, decision D1).
#
#   build_panel.sh            write regions.bed, backbone_chr22_hm3.bed, samples.tsv
#   build_panel.sh --check    also run the D1 checks and write panel_checks.md
#   build_panel.sh --verify   rebuild into a temp dir and compare with the committed files
#
# Needs the nftk-test-data conda env (environment.yml) on PATH. Downloads are
# cached in cache/panel/ (gitignored). Outputs are plain sorted text, so a
# rebuild is byte-identical.
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
CACHE="${HERE}/cache/panel"
SCRIPTS="${HERE}/scripts"
MODE="${1:-build}"
OUT="${HERE}"

# ---- pinned sources -------------------------------------------------------
SAMPLE_SEED="nftk-panel-v1"
KG_BASE="http://ftp.1000genomes.ebi.ac.uk/vol1/ftp"
KG_PED="${KG_BASE}/data_collections/1000G_2504_high_coverage/20130606_g1k_3202_samples_ped_population.txt"
KG_UNREL="${KG_BASE}/release/20130502/integrated_call_samples_v3.20130502.ALL.panel"
KG_VCF="${KG_BASE}/data_collections/1000G_2504_high_coverage/working/20220422_3202_phased_SNV_INDEL_SV/1kGP_high_coverage_Illumina.@CHR@.filtered.SNV_INDEL_SV_phased_panel.vcf.gz"
HAPMAP="https://storage.googleapis.com/gcp-public-data--broad-references/hg38/v0/hapmap_3.3.hg38.vcf.gz"
# Used by --check only:
ENSEMBL_GTF="https://ftp.ensembl.org/pub/release-113/gtf/homo_sapiens/Homo_sapiens.GRCh38.113.gtf.gz"
CLINVAR_DATE="20261122"
CLINVAR="https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/archive_2.0/2026/clinvar_${CLINVAR_DATE}.vcf.gz"
GWAS_DATE="2026/11/19"
GWAS="https://ftp.ebi.ac.uk/pub/databases/gwas/releases/${GWAS_DATE}/gwas-catalog-associations-full.zip"
GTEX_API="https://gtexportal.org/api/v2/association/egene?datasetId=gtex_v8&itemsPerPage=100000&page=0&tissueSiteDetailId="
GTEX_TISSUES="Whole_Blood Liver"

# ---- the region panel (D1): whole 1 Mb VEP cache bins, GRCh38 --------------
# BED is 0-based half-open: chr1 55000000 56000000 == chr1:55,000,001-56,000,000.
REGIONS="chr1	55000000	56000000	R1	PCSK9
chr2	20000000	22000000	R2	APOB
chr10	112000000	114000000	R3	TCF7L2
chr19	11000000	12000000	R4	LDLR
chr19	44000000	46000000	R5	APOE;TOMM40;APOC1
chr22	36000000	37000000	R6	APOL1;MYH9
chr22	43000000	44000000	R7	PNPLA3;SAMM50"

fetch() {  # fetch <url> <dest>: download once into the cache
    local url="$1" dest="$2"
    if [[ ! -s "${dest}" ]]; then
        curl -sSfL --retry 3 -o "${dest}.part" "${url}"
        mv "${dest}.part" "${dest}"
    fi
}

build() {
    local out="$1"
    mkdir -p "${CACHE}"
    # bcftools saves remote .tbi indexes in the working directory: keep them in the cache.
    cd "${CACHE}"

    printf '%s\n' "${REGIONS}" > "${out}/regions.bed"

    # Backbone: every biallelic PASS SNP of HapMap 3.3 (Broad hg38 liftover) on chr22.
    if [[ ! -s "${CACHE}/hapmap_3.3.hg38.chr22.vcf.gz" ]]; then
        bcftools view -r chr22 -Oz -o "${CACHE}/hapmap_3.3.hg38.chr22.vcf.gz.part" "${HAPMAP}"
        mv "${CACHE}/hapmap_3.3.hg38.chr22.vcf.gz.part" "${CACHE}/hapmap_3.3.hg38.chr22.vcf.gz"
        bcftools index -f -t "${CACHE}/hapmap_3.3.hg38.chr22.vcf.gz"
    fi
    bcftools view -f PASS -m2 -M2 -v snps "${CACHE}/hapmap_3.3.hg38.chr22.vcf.gz" \
        | bcftools query -f '%CHROM\t%POS0\t%END\t%ID\n' \
        | LC_ALL=C sort -k1,1 -k2,2n -k4,4 -u > "${out}/backbone_chr22_hm3.bed"

    fetch "${KG_PED}" "${CACHE}/20130606_g1k_3202_samples_ped_population.txt"
    fetch "${KG_UNREL}" "${CACHE}/integrated_call_samples_v3.20130502.ALL.panel"
    python -I "${SCRIPTS}/select_samples.py" \
        "${CACHE}/20130606_g1k_3202_samples_ped_population.txt" \
        "${CACHE}/integrated_call_samples_v3.20130502.ALL.panel" \
        "${SAMPLE_SEED}" "${out}/samples.tsv"

    # Every chosen sample must be in the 30x phased panel.
    bcftools query -l "${KG_VCF//@CHR@/chr22}" | LC_ALL=C sort > "${CACHE}/kg_phased_samples.txt"
    local n_missing
    n_missing=$(tail -n +2 "${out}/samples.tsv" | cut -f1 | LC_ALL=C sort \
        | LC_ALL=C comm -23 - "${CACHE}/kg_phased_samples.txt" | wc -l)
    if [[ "${n_missing}" -ne 0 ]]; then
        echo "ERROR: ${n_missing} chosen samples are not in the 30x phased panel" >&2
        exit 1
    fi
}

check() {
    local out="$1"
    fetch "${ENSEMBL_GTF}" "${CACHE}/Homo_sapiens.GRCh38.113.gtf.gz"
    fetch "${GWAS}" "${CACHE}/gwas-catalog-associations-full_${GWAS_DATE//\//-}.zip"

    # ClinVar uses bare chromosome names; slice the panel with remote tabix.
    local bare="${CACHE}/regions_nochr.txt"
    sed 's/^chr//' "${out}/regions.bed" | awk -F'\t' '{print $1"\t"$2+1"\t"$3}' > "${bare}"
    if [[ ! -s "${CACHE}/clinvar_${CLINVAR_DATE}.panel.vcf.gz" ]]; then
        bcftools view -R "${bare}" -Oz -o "${CACHE}/clinvar_${CLINVAR_DATE}.panel.vcf.gz.part" "${CLINVAR}"
        mv "${CACHE}/clinvar_${CLINVAR_DATE}.panel.vcf.gz.part" "${CACHE}/clinvar_${CLINVAR_DATE}.panel.vcf.gz"
    fi

    mkdir -p "${CACHE}/gtex"
    local t
    for t in ${GTEX_TISSUES}; do
        fetch "${GTEX_API}${t}" "${CACHE}/gtex/${t}.json"
    done

    # 1000G 30x: records present (AC>0) in the 500 chosen samples, panel regions only.
    local kg_sites="${CACHE}/kg_panel_sites.tsv"
    if [[ ! -s "${kg_sites}" ]]; then
        tail -n +2 "${out}/samples.tsv" | cut -f1 > "${CACHE}/samples.txt"
        : > "${kg_sites}.part"
        local chrom
        for chrom in $(cut -f1 "${out}/regions.bed" | uniq); do
            awk -F'\t' -v c="${chrom}" '$1==c {print $1"\t"$2+1"\t"$3}' "${out}/regions.bed" > "${CACHE}/r.txt"
            bcftools view -R "${CACHE}/r.txt" -S "${CACHE}/samples.txt" "${KG_VCF//@CHR@/${chrom}}" -Ou \
                | bcftools view -c1 -Ou \
                | bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\n' >> "${kg_sites}.part"
        done
        mv "${kg_sites}.part" "${kg_sites}"
    fi

    python -I "${SCRIPTS}/panel_checks.py" "${out}/regions.bed" "${out}/backbone_chr22_hm3.bed" \
        "${CACHE}/Homo_sapiens.GRCh38.113.gtf.gz" "${CACHE}/clinvar_${CLINVAR_DATE}.panel.vcf.gz" \
        "${CACHE}/gwas-catalog-associations-full_${GWAS_DATE//\//-}.zip" "${CACHE}/gtex" "${kg_sites}" \
        > "${out}/panel_checks.md"
}

case "${MODE}" in
    build) build "${OUT}" ;;
    --check) build "${OUT}"; check "${OUT}" ;;
    --verify)
        tmp="$(mktemp -d)"
        trap 'rm -rf "${tmp}"' EXIT
        build "${tmp}"
        for f in regions.bed backbone_chr22_hm3.bed samples.tsv; do
            cmp "${tmp}/${f}" "${OUT}/${f}"
        done
        echo "verify OK: regions.bed backbone_chr22_hm3.bed samples.tsv match"
        ;;
    *) echo "usage: $0 [--check|--verify]" >&2; exit 2 ;;
esac
