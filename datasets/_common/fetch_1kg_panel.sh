#!/usr/bin/env bash
# Fetch the 1000 Genomes 30x phased GRCh38 VCFs (NYGC) subset to the region panel,
# the chr22 HapMap3 backbone and the 500 samples (BUILD_PLAN step 2, decision D2).
#
#   fetch_1kg_panel.sh            build cache/1kg_panel/1kGP_30x_panel500.vcf.gz once (no-op if present)
#   fetch_1kg_panel.sh --force    rebuild even if the cached file exists
#   fetch_1kg_panel.sh --verify   rebuild into a temp dir and compare the content hash and
#                                 record counts with the committed 1kg_panel.manifest.tsv
#
# Needs the nftk-test-data conda env (environment.yml) on PATH. Reads remote indexed
# VCFs: panel regions with `bcftools view -R` (index jumps, no full download); the chr22
# backbone streams the chr22 file once (446 MB) because its 47k SNPs span all of chr22.
#
# Output (gitignored cache, reused by every dataset build):
#   cache/1kg_panel/1kGP_30x_panel500.vcf.gz (+ .tbi)
# Committed alongside this script:
#   1kg_panel.manifest.tsv   record counts per part and the content sha256
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
CACHE="${HERE}/cache/1kg_panel"
MANIFEST="${HERE}/1kg_panel.manifest.tsv"
REGIONS_BED="${HERE}/regions.bed"
BACKBONE_BED="${HERE}/backbone_chr22_hm3.bed"
SAMPLES_TSV="${HERE}/samples.tsv"
OUT_NAME="1kGP_30x_panel500.vcf.gz"
MODE="${1:-build}"

# ---- pinned source (IGSR, NYGC 30x phased panel, 2022-04-22; files dated 2022-04-25) --
KG_VCF="http://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20220422_3202_phased_SNV_INDEL_SV/1kGP_high_coverage_Illumina.@CHR@.filtered.SNV_INDEL_SV_phased_panel.vcf.gz"
# INFO kept from the source: CM (interpolated cM position, from the phasing genetic map).
# AC/AN/AF are recomputed on the 500 samples; the other INFO tags describe the full
# 3,202-sample panel and would be wrong for the subset, so they are dropped.
KEEP_INFO="INFO/CM"

log() { printf '[fetch_1kg_panel] %s\n' "$*" >&2; }

# subset <url> <bcftools location args...> -> uncompressed BCF on stdout
# Sample subset, INFO cleanup, AC/AN/AF on the 500 samples, then drop records with AC=0.
subset() {
    local url="$1"; shift
    bcftools view --no-version "$@" -S "${WORK}/samples.txt" -Ou "${url}" \
        | bcftools annotate --no-version -x "^${KEEP_INFO}" -Ou \
        | bcftools +fill-tags --no-version -Ou -- -t AC,AN,AF \
        | bcftools view --no-version -c1 -Ou
}

build() {
    WORK="$1"
    mkdir -p "${WORK}"
    # bcftools saves remote .tbi indexes in the working directory: keep them out of the repo.
    mkdir -p "${CACHE}/idx"
    cd "${CACHE}/idx"

    tail -n +2 "${SAMPLES_TSV}" | cut -f1 > "${WORK}/samples.txt"
    [[ "$(wc -l < "${WORK}/samples.txt")" -eq 500 ]] || { log "expected 500 samples"; exit 1; }

    local parts=() chrom url
    # 1. Panel regions R1-R7: every variant type, records whose POS lies in a region.
    #    (--regions-overlap pos: an SV that starts before a region but spans into it is not kept,
    #    so every POS stays inside regions.bed.)
    for chrom in $(cut -f1 "${REGIONS_BED}" | uniq); do
        url="${KG_VCF//@CHR@/${chrom}}"
        awk -F'\t' -v c="${chrom}" '$1==c {print $1"\t"$2+1"\t"$3}' "${REGIONS_BED}" > "${WORK}/regions.${chrom}.txt"
        log "panel regions on ${chrom}"
        subset "${url}" -R "${WORK}/regions.${chrom}.txt" --regions-overlap pos \
            | bcftools view --no-version -Ob --write-index=csi -o "${WORK}/panel.${chrom}.bcf"
        parts+=("${WORK}/panel.${chrom}.bcf")
    done

    # 2. chr22 backbone: SNP records at the HapMap3 positions outside R6/R7 (R6/R7 records
    #    are already in part 1 with all variant types). Streams the chr22 file once.
    awk -F'\t' '$1=="chr22" {print $1"\t"$2"\t"$3}' "${REGIONS_BED}" > "${WORK}/chr22_regions.bed"
    awk -F'\t' 'NR==FNR {s[NR]=$2; e[NR]=$3; n=NR; next}
                { inr=0; for (i=1;i<=n;i++) if ($3>s[i] && $3<=e[i]) inr=1;
                  if (!inr) print $1"\t"$3 }' \
        "${WORK}/chr22_regions.bed" "${BACKBONE_BED}" > "${WORK}/backbone_targets.tsv"
    log "chr22 backbone ($(wc -l < "${WORK}/backbone_targets.tsv") target positions; streams chr22)"
    subset "${KG_VCF//@CHR@/chr22}" -T "${WORK}/backbone_targets.tsv" -v snps \
        | bcftools view --no-version -Ob --write-index=csi -o "${WORK}/backbone.chr22.bcf"
    parts+=("${WORK}/backbone.chr22.bcf")

    # 3. Merge in coordinate order (parts are disjoint by position), bgzip + tabix.
    log "merging ${#parts[@]} parts"
    bcftools concat --no-version -a -Oz -o "${WORK}/${OUT_NAME}" "${parts[@]}"
    tabix -f -p vcf "${WORK}/${OUT_NAME}"

    write_manifest "${WORK}" "${WORK}/manifest.tsv"
}

# Content hash: the decompressed VCF text (header + records). Not the .gz bytes, which can
# change with the htslib version; the content does not.
content_sha() { bcftools view --no-version -Ov "$1" | sha256sum | cut -d' ' -f1; }

write_manifest() {
    local work="$1" out="$2" vcf="$1/${OUT_NAME}"
    {
        printf 'key\tvalue\n'
        printf 'file\t%s\n' "${OUT_NAME}"
        printf 'samples\t%s\n' "$(bcftools query -l "${vcf}" | wc -l)"
        printf 'records\t%s\n' "$(bcftools view -H "${vcf}" | wc -l)"
        local part
        for part in $(cut -f1 "${REGIONS_BED}" | uniq | sed 's/^/panel./') backbone.chr22; do
            printf 'records.%s\t%s\n' "${part}" "$(bcftools view -H "${work}/${part}.bcf" | wc -l)"
        done
        local id chr s e
        while IFS=$'\t' read -r chr s e id _; do
            printf 'records.%s\t%s\n' "${id}" "$(bcftools view -H -r "${chr}:$((s+1))-${e}" --regions-overlap pos "${vcf}" | wc -l)"
        done < "${REGIONS_BED}"
        printf 'records.snv\t%s\n' "$(bcftools view -H -v snps "${vcf}" | wc -l)"
        printf 'records.indel\t%s\n' "$(bcftools view -H -v indels "${vcf}" | wc -l)"
        printf 'records.symbolic_sv\t%s\n' "$(bcftools view -H "${vcf}" | awk -F'\t' '$5 ~ /^</' | wc -l)"
        printf 'records.other\t%s\n' "$(bcftools view -H -V snps,indels "${vcf}" | awk -F'\t' '$5 !~ /^</' | wc -l)"
        printf 'multiallelic_positions\t%s\n' "$(bcftools query -f '%CHROM\t%POS\n' "${vcf}" | uniq -d | wc -l)"
        printf 'backbone_snps_found\t%s\n' "$(LC_ALL=C comm -12 \
            <(awk -F'\t' '{print $1":"$3}' "${BACKBONE_BED}" | LC_ALL=C sort -u) \
            <(bcftools query -i 'TYPE="snp"' -f '%CHROM:%POS\n' "${vcf}" | LC_ALL=C sort -u) | wc -l)"
        printf 'content_sha256\t%s\n' "$(content_sha "${vcf}")"
    } > "${out}"
}

case "${MODE}" in
    build|--force)
        if [[ "${MODE}" == build && -s "${CACHE}/${OUT_NAME}" && -s "${CACHE}/${OUT_NAME}.tbi" ]]; then
            log "cached: ${CACHE}/${OUT_NAME} (use --force to rebuild)"
            exit 0
        fi
        tmp="${CACHE}/tmp.$$"
        trap 'rm -rf "${tmp}"' EXIT
        build "${tmp}"
        mv "${tmp}/${OUT_NAME}" "${CACHE}/${OUT_NAME}"
        mv "${tmp}/${OUT_NAME}.tbi" "${CACHE}/${OUT_NAME}.tbi"
        cp "${tmp}/manifest.tsv" "${MANIFEST}"
        log "wrote ${CACHE}/${OUT_NAME} and ${MANIFEST}"
        ;;
    --verify)
        [[ -s "${MANIFEST}" ]] || { log "no committed manifest to verify against"; exit 1; }
        tmp="$(mktemp -d)"
        trap 'rm -rf "${tmp}"' EXIT
        build "${tmp}"
        diff "${MANIFEST}" "${tmp}/manifest.tsv"
        log "verify OK: rebuild matches ${MANIFEST}"
        ;;
    *) echo "usage: $0 [--force|--verify]" >&2; exit 2 ;;
esac
