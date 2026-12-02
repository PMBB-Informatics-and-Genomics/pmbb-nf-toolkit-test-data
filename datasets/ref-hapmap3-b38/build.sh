#!/usr/bin/env bash
# REF_HAPMAP3_B38: HapMap 3.3 SNPs on GRCh38 for the region panel R1-R7 plus the whole of chr22
# (the backbone), as a BED, a PLINK range file, an LDSC-style snplist and chr:pos:ref:alt IDs.
# BUILD_PLAN step 6; decision in docs/DECISIONS.md.
#
#   build.sh            build into out/ (removes any old out/ first)
#   build.sh --verify   build into a temp dir and compare against the committed SHA256SUMS
#
# Needs the nftk-test-data conda env (datasets/_common/environment.yml) on PATH.
# Source: the Broad GATK-bundle hapmap_3.3.hg38.vcf.gz (same file and filter as
# datasets/_common/backbone_chr22_hm3.bed). chr22 comes from the shared cache
# datasets/_common/cache/panel/ (fetched here if missing); R1-R5 are read with remote tabix and
# cached in datasets/_common/cache/ref_hapmap3/.
#
# Output (out/, published as release ref-hapmap3-b38-v<N>), prefix ref_hapmap3_b38_panel:
#   .bed              chrom, POS-1, POS, rsID, REF, ALT   (0-based BED; plink2 --extract bed0)
#   .range.txt        chrom, POS, POS, rsID               (1-based; plink2/plink --extract range)
#   .snplist          SNP A1 A2 (rsID, A1 = ALT, A2 = REF; ldsc munge_sumstats --merge-alleles)
#   .variant_ids.txt  chr:pos:ref:alt (the core genotype fixture's ID scheme; plink2 --extract)
#   .manifest.tsv     counts
#   SHA256SUMS
set -euo pipefail
export LC_ALL=C

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
COMMON="$(cd "${HERE}/../_common" && pwd)"
REGIONS_BED="${COMMON}/regions.bed"
BACKBONE_BED="${COMMON}/backbone_chr22_hm3.bed"
CHR22_CACHE="${COMMON}/cache/panel/hapmap_3.3.hg38.chr22.vcf.gz"
REGION_CACHE="${COMMON}/cache/ref_hapmap3/hapmap_3.3.hg38.panel_regions.vcf.gz"
P="ref_hapmap3_b38_panel"
MODE="${1:-build}"

# ---- pinned source (same file as build_panel.sh and the core genotype build) --------------
HAPMAP_URL="https://storage.googleapis.com/gcp-public-data--broad-references/hg38/v0/hapmap_3.3.hg38.vcf.gz"
CHROM_ORDER=(chr1 chr2 chr10 chr19 chr22)

log() { printf '[ref-hapmap3-b38] %s\n' "$*" >&2; }

remote_slice() {  # remote_slice <dest.vcf.gz> <bcftools region args...>
    local dest="$1"; shift
    mkdir -p "$(dirname "${dest}")"
    # run inside the cache dir: bcftools saves the remote .tbi in the working directory
    (cd "$(dirname "${dest}")" &&
        bcftools view --no-version "$@" -Oz -o "${dest}.part" "${HAPMAP_URL}")
    mv "${dest}.part" "${dest}"
    tabix -f -p vcf "${dest}"
}

ensure_inputs() {
    if [[ ! -s "${CHR22_CACHE}" ]]; then
        log "fetching HapMap 3.3 hg38 chr22 (remote tabix)"
        remote_slice "${CHR22_CACHE}" -r chr22
    fi
    if [[ ! -s "${REGION_CACHE}" ]]; then
        log "fetching HapMap 3.3 hg38 R1-R7 (remote tabix)"
        local regions
        regions="$(awk -F'\t' '{printf "%s%s:%d-%d", (NR>1?",":""), $1, $2+1, $3}' "${REGIONS_BED}")"
        remote_slice "${REGION_CACHE}" -r "${regions}" --regions-overlap pos
    fi
}

build() {
    local out="$1" w="$1/tmp"
    mkdir -p "${w}"
    # Same filter as the backbone (DECISIONS.md D1.3): PASS, biallelic, SNP. No MAF filter.
    # 7 chr22 records carry merged IDs ('rs9617611,rs12170671'): keep the first rsID.
    local q=(bcftools query -f '%CHROM\t%POS\t%ID\t%REF\t%ALT\n')
    awk -F'\t' '{print $1"\t"$2+1"\t"$3}' "${REGIONS_BED}" > "${w}/regions.txt"
    {
        bcftools view --no-version -R "${w}/regions.txt" --regions-overlap pos \
            -f PASS -m2 -M2 -v snps "${REGION_CACHE}" | "${q[@]}"
        bcftools view --no-version -f PASS -m2 -M2 -v snps "${CHR22_CACHE}" | "${q[@]}"
    } | awk -F'\t' -v OFS='\t' '{sub(/,.*/, "", $3); print}' | sort -u > "${w}/sites.unsorted"
    # karyotypic order (chr1, chr2, chr10, chr19, chr22), then position, rsID
    local i c
    : > "${w}/sites.tsv"
    for i in "${!CHROM_ORDER[@]}"; do
        c="${CHROM_ORDER[${i}]}"
        awk -F'\t' -v c="${c}" '$1==c' "${w}/sites.unsorted" | sort -t$'\t' -k2,2n -k3,3 >> "${w}/sites.tsv"
    done
    [[ "$(wc -l < "${w}/sites.tsv")" -eq "$(wc -l < "${w}/sites.unsorted")" ]] \
        || { log "sites on chromosomes outside the panel"; exit 1; }

    awk -F'\t' -v OFS='\t' '{print $1, $2-1, $2, $3, $4, $5}' "${w}/sites.tsv" > "${out}/${P}.bed"
    awk -F'\t' -v OFS='\t' '{print $1, $2, $2, $3}' "${w}/sites.tsv" > "${out}/${P}.range.txt"
    { printf 'SNP\tA1\tA2\n'; awk -F'\t' -v OFS='\t' '{print $3, $5, $4}' "${w}/sites.tsv"; } > "${out}/${P}.snplist"
    awk -F'\t' '{print $1":"$2":"$4":"$5}' "${w}/sites.tsv" > "${out}/${P}.variant_ids.txt"

    check "${out}" "${w}"
    write_manifest "${out}" "${w}"
    rm -rf "${w}"
    (cd "${out}" && find . -type f ! -name SHA256SUMS -printf '%P\n' | sort | xargs -d '\n' sha256sum) > "${out}/SHA256SUMS"
}

check() {
    local out="$1" w="$2"
    # chr22 part is exactly the committed backbone (D1.3)
    cmp -s <(awk -F'\t' -v OFS='\t' '$1=="chr22" {print $1, $2, $3, $4}' "${out}/${P}.bed" | sort -k1,1 -k2,2n -k4,4) \
        <(awk -F'\t' -v OFS='\t' '{sub(/,.*/, "", $4); print}' "${BACKBONE_BED}" | sort -k1,1 -k2,2n -k4,4) || { log "chr22 sites differ from backbone_chr22_hm3.bed"; exit 1; }
    # every site is inside regions.bed or on chr22
    if [[ -n "$(awk -F'\t' '$1!="chr22"' "${out}/${P}.bed" | bedtools intersect -v -a - -b "${REGIONS_BED}")" ]]; then
        log "sites outside the panel"; exit 1
    fi
    # rsIDs present and unique; no duplicate chr:pos:ref:alt
    if [[ -n "$(awk -F'\t' '$4 !~ /^rs[0-9]+$/' "${out}/${P}.bed")" ]]; then log "missing or odd rsID"; exit 1; fi
    if [[ -n "$(cut -f4 "${out}/${P}.bed" | sort | uniq -d)" ]]; then log "duplicate rsIDs"; exit 1; fi
    if [[ -n "$(sort "${out}/${P}.variant_ids.txt" | uniq -d)" ]]; then log "duplicate variant IDs"; exit 1; fi
}

write_manifest() {
    local out="$1" bed="$1/${P}.bed" chr s e id c
    {
        printf 'key\tvalue\n'
        printf 'snps\t%s\n' "$(wc -l < "${bed}")"
        while IFS=$'\t' read -r chr s e id _; do
            printf 'snps.%s\t%s\n' "${id}" "$(awk -F'\t' -v c="${chr}" -v s="${s}" -v e="${e}" '$1==c && $3>s && $3<=e' "${bed}" | wc -l)"
        done < "${REGIONS_BED}"
        for c in "${CHROM_ORDER[@]}"; do
            printf 'snps.%s\t%s\n' "${c}" "$(awk -F'\t' -v c="${c}" '$1==c' "${bed}" | wc -l)"
        done
        printf 'snps.backbone_chr22\t%s\n' "$(wc -l < "${BACKBONE_BED}")"
        printf 'positions_with_several_snps\t%s\n' "$(cut -f1,3 "${bed}" | uniq -d | wc -l)"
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
