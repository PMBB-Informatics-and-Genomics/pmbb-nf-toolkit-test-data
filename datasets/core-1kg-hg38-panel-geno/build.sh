#!/usr/bin/env bash
# CORE_1KG_HG38_PANEL_GENO (and REF_1KG_HG38_PLINK in CI): 500 1000 Genomes 30x samples x the
# region panel R1-R7 + the chr22 HapMap3 backbone, in every genotype format the pipelines read.
# BUILD_PLAN step 3, decision D3 in docs/DECISIONS.md.
#
#   build.sh            build into out/ (removes any old out/ first)
#   build.sh --verify   build into a temp dir and compare against the committed SHA256SUMS
#
# Needs the nftk-test-data conda env (datasets/_common/environment.yml) on PATH.
# Input: the shared 1000G panel subset (datasets/_common/cache/1kg_panel/, built by
# datasets/_common/fetch_1kg_panel.sh, which this script runs if the cache is missing) and the
# HapMap 3.3 hg38 chr22 slice (datasets/_common/cache/panel/, fetched here if missing).
#
# Output (out/, published as release core-1kg-hg38-panel-geno-v<N>), prefix core_1kg_hg38_panel:
#   .bed/.bim/.fam  .pgen/.pvar/.psam  .bgen/.bgen.bgi/.sample  .vcf.gz/.vcf.gz.tbi (GT + DS)
#   .samples.tsv                 sample, population, superpopulation, sex
#   .superpop_ld_ref.tar.gz      {ANC}/{ANC}.chr{N}.snp.biallelic.dedup.{bed,bim,fam}
#   .manifest.tsv                variant counts
#   SHA256SUMS
set -euo pipefail
export LC_ALL=C

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
COMMON="$(cd "${HERE}/../_common" && pwd)"
SRC_VCF="${COMMON}/cache/1kg_panel/1kGP_30x_panel500.vcf.gz"
HAPMAP_CACHE="${COMMON}/cache/panel/hapmap_3.3.hg38.chr22.vcf.gz"
REGIONS_BED="${COMMON}/regions.bed"
SAMPLES_TSV="${COMMON}/samples.tsv"
P="core_1kg_hg38_panel"
MODE="${1:-build}"

# ---- pinned source for the backbone allele check (same file as build_panel.sh) ----------
HAPMAP_URL="https://storage.googleapis.com/gcp-public-data--broad-references/hg38/v0/hapmap_3.3.hg38.vcf.gz"
# ---- filters (DECISIONS.md D3) -----------------------------------------------------------
REGION_MIN_MAC=3       # R1-R7: SNVs + indels with minor allele count >= 3 in the 500 samples
BACKBONE_MIN_MAF=0.01  # chr22 backbone: HapMap3 SNPs (REF/ALT as in HapMap) with MAF >= 1%
SUPERPOPS=(AFR AMR EAS EUR SAS)
PLINK2=(plink2 --threads 1 --memory 2000 --output-chr chrM)

log() { printf '[core-1kg-hg38-panel-geno] %s\n' "$*" >&2; }

ensure_inputs() {
    if [[ ! -s "${SRC_VCF}" ]]; then
        log "shared 1000G subset missing; running _common/fetch_1kg_panel.sh (about 10 min)"
        "${COMMON}/fetch_1kg_panel.sh"
    fi
    if [[ ! -s "${HAPMAP_CACHE}" ]]; then
        log "fetching HapMap 3.3 hg38 chr22 (remote tabix)"
        mkdir -p "$(dirname "${HAPMAP_CACHE}")"
        (cd "$(dirname "${HAPMAP_CACHE}")" &&
            bcftools view --no-version -r chr22 -Oz -o "${HAPMAP_CACHE}.part" "${HAPMAP_URL}")
        mv "${HAPMAP_CACHE}.part" "${HAPMAP_CACHE}"
        tabix -f -p vcf "${HAPMAP_CACHE}"
    fi
}

build() {
    local out="$1" w="$1/tmp"
    mkdir -p "${w}"

    # -- samples: FID = IID = 1000G sample ID; PLINK sex 1 = male, 2 = female -------------
    tail -n +2 "${SAMPLES_TSV}" | cut -f1 > "${w}/samples.txt"
    awk -F'\t' 'NR>1 {print $1"\t"$1"\t"($4=="male"?1:($4=="female"?2:0))}' "${SAMPLES_TSV}" \
        | { printf '#FID\tIID\tSEX\n'; cat; } > "${w}/sex.tsv"
    if awk -F'\t' 'NR>1 && $3==0' "${w}/sex.tsv" | grep -q .; then log "unknown sex in samples.tsv"; exit 1; fi
    local anc
    for anc in "${SUPERPOPS[@]}"; do
        awk -F'\t' -v a="${anc}" 'NR>1 && $3==a {print $1"\t"$1}' "${SAMPLES_TSV}" > "${w}/keep.${anc}.txt"
        [[ "$(wc -l < "${w}/keep.${anc}.txt")" -eq 100 ]] || { log "expected 100 ${anc} samples"; exit 1; }
    done
    cp "${SAMPLES_TSV}" "${out}/${P}.samples.tsv"

    # -- variant selection (bcftools) -----------------------------------------------------
    # Sample order check: the shared subset must hold exactly samples.tsv, in order.
    cmp -s <(bcftools query -l "${SRC_VCF}") "${w}/samples.txt" || { log "sample order differs from samples.tsv"; exit 1; }
    awk -F'\t' '{print $1"\t"$2+1"\t"$3}' "${REGIONS_BED}" > "${w}/regions.txt"
    # HapMap3 chr22 biallelic PASS SNPs, as chr:pos:ref:alt IDs (allele match for the backbone)
    bcftools view -f PASS -m2 -M2 -v snps "${HAPMAP_CACHE}" \
        | bcftools query -f '%CHROM:%POS:%REF:%ALT\n' | sort -u > "${w}/hapmap_ids.txt"

    # IDs: chr:pos:ref:alt. Symbolic SVs (<DEL>, <DUP>, ...) are dropped. INFO is dropped
    # (AC/AN/AF would be wrong in the per-superpopulation files; CM is not needed here).
    local norm=(bcftools annotate --no-version -x INFO --set-id '%CHROM:%POS:%REF:%FIRST_ALT' -Ou)
    # (a) panel regions R1-R7: SNVs + indels, minor allele count >= REGION_MIN_MAC
    bcftools view --no-version -R "${w}/regions.txt" --regions-overlap pos -e 'ALT~"<"' \
            --min-ac "${REGION_MIN_MAC}:minor" -Ou "${SRC_VCF}" \
        | "${norm[@]}" | bcftools view --no-version -Ob -o "${w}/regions.bcf"
    # (b) chr22 backbone (records outside R1-R7): SNPs whose chr:pos:ref:alt is a HapMap3 SNP, MAF >= 1%
    bcftools view --no-version -r chr22 -T ^"${w}/regions.txt" --targets-overlap pos -v snps \
            -q "${BACKBONE_MIN_MAF}:minor" -Ou "${SRC_VCF}" \
        | "${norm[@]}" | bcftools view --no-version -i "ID=@${w}/hapmap_ids.txt" -Ob -o "${w}/backbone.bcf"
    bcftools index -f "${w}/regions.bcf"
    bcftools index -f "${w}/backbone.bcf"
    bcftools concat --no-version -a -Ob -o "${w}/panel.bcf" "${w}/regions.bcf" "${w}/backbone.bcf"

    # -- PLINK 2 master fileset, then every other format from it ---------------------------
    log "pgen/pvar/psam"
    "${PLINK2[@]}" --bcf "${w}/panel.bcf" --double-id --update-sex "${w}/sex.tsv" \
        --new-id-max-allele-len 1000 --make-pgen --out "${w}/${P}" > /dev/null
    log "bed/bim/fam"
    "${PLINK2[@]}" --pfile "${w}/${P}" --make-bed --out "${w}/${P}" > /dev/null
    log "bgen 1.2 (8-bit, REF first) + .sample + .bgi"
    "${PLINK2[@]}" --pfile "${w}/${P}" --export bgen-1.2 bits=8 ref-first id-paste=iid \
        --out "${w}/${P}" > /dev/null 2>&1
    bgenix -g "${w}/${P}.bgen" -index -clobber > /dev/null 2>&1
    # bgenix stores the file path, mtime and creation time in the index: make them fixed.
    python3 -I - "${w}/${P}.bgen.bgi" "${P}.bgen" <<'PY'
import sqlite3, sys
con = sqlite3.connect(sys.argv[1])
con.execute("UPDATE Metadata SET filename = ?, last_write_time = 0, index_creation_time = 0", (sys.argv[2],))
con.commit()
con.execute("VACUUM")
con.close()
PY
    log "VCF with GT + DS"
    "${PLINK2[@]}" --pfile "${w}/${P}" --export vcf vcf-dosage=DS-force id-paste=iid \
        --out "${w}/${P}" > /dev/null
    grep -v '^##fileDate=' "${w}/${P}.vcf" | bgzip -c > "${w}/${P}.vcf.gz"
    tabix -f -p vcf "${w}/${P}.vcf.gz"
    local ext
    for ext in pgen pvar psam bed bim fam bgen bgen.bgi sample vcf.gz vcf.gz.tbi; do
        mv "${w}/${P}.${ext}" "${out}/${P}.${ext}"
    done

    # -- per-superpopulation LD reference (REF_1KG_HG38_PLINK layout) ----------------------
    # {ANC}/{ANC}.chr{N}.snp.biallelic.dedup: SNPs only, positions with a single record
    # (multiallelic positions dropped), polymorphic in that superpopulation's 100 samples.
    log "per-superpopulation LD reference"
    awk -F'\t' '{k=$1":"$4; n[k]++; id[NR]=$2; key[NR]=k} END {for (i=1;i<=NR;i++) if (n[key[i]]>1) print id[i]}' \
        "${out}/${P}.bim" > "${w}/multi_pos_ids.txt"
    local ld="${w}/ld" chrom
    for anc in "${SUPERPOPS[@]}"; do
        mkdir -p "${ld}/${anc}"
        for chrom in $(cut -f1 "${REGIONS_BED}" | uniq); do
            "${PLINK2[@]}" --pfile "${out}/${P}" --keep "${w}/keep.${anc}.txt" --chr "${chrom}" \
                --snps-only just-acgt --max-alleles 2 --exclude "${w}/multi_pos_ids.txt" --mac 1 \
                --make-bed --out "${ld}/${anc}/${anc}.${chrom}.snp.biallelic.dedup" > /dev/null
            rm -f "${ld}/${anc}/${anc}.${chrom}.snp.biallelic.dedup.log"
        done
    done
    tar --sort=name --mtime='@0' --owner=0 --group=0 --numeric-owner --format=gnu \
        -C "${ld}" -cf - "${SUPERPOPS[@]}" | bgzip -c > "${out}/${P}.superpop_ld_ref.tar.gz"

    write_manifest "${out}" "${w}"
    rm -rf "${w}"
    (cd "${out}" && find . -type f ! -name SHA256SUMS -printf '%P\n' | sort | xargs -d '\n' sha256sum) > "${out}/SHA256SUMS"
}

write_manifest() {
    local out="$1" w="$2" bim="$1/${P}.bim" id chr s e anc chrom
    {
        printf 'key\tvalue\n'
        printf 'samples\t%s\n' "$(wc -l < "${out}/${P}.fam")"
        printf 'variants\t%s\n' "$(wc -l < "${bim}")"
        printf 'variants.regions\t%s\n' "$(bcftools view -H "${w}/regions.bcf" | wc -l)"
        printf 'variants.backbone\t%s\n' "$(bcftools view -H "${w}/backbone.bcf" | wc -l)"
        while IFS=$'\t' read -r chr s e id _; do
            printf 'variants.%s\t%s\n' "${id}" "$(awk -F'\t' -v c="${chr}" -v s="${s}" -v e="${e}" '$1==c && $4>s && $4<=e' "${bim}" | wc -l)"
        done < "${REGIONS_BED}"
        for chrom in $(cut -f1 "${REGIONS_BED}" | uniq); do
            printf 'variants.%s\t%s\n' "${chrom}" "$(awk -F'\t' -v c="${chrom}" '$1==c' "${bim}" | wc -l)"
        done
        printf 'variants.snv\t%s\n' "$(awk -F'\t' 'length($5)==1 && length($6)==1' "${bim}" | wc -l)"
        printf 'variants.indel\t%s\n' "$(awk -F'\t' 'length($5)!=1 || length($6)!=1' "${bim}" | wc -l)"
        printf 'multiallelic_positions\t%s\n' "$(cut -f1,4 "${bim}" | uniq -d | wc -l)"
        for anc in "${SUPERPOPS[@]}"; do
            printf 'ld_ref.%s.snps\t%s\n' "${anc}" "$(cat "${w}/ld/${anc}"/*.bim | wc -l)"
        done
        printf 'content_sha256.pvar\t%s\n' "$(sha256sum < "${out}/${P}.pvar" | cut -d' ' -f1)"
        printf 'content_sha256.vcf\t%s\n' "$(bgzip -dc "${out}/${P}.vcf.gz" | sha256sum | cut -d' ' -f1)"
    } > "${out}/${P}.manifest.tsv"
}

case "${MODE}" in
    build)
        ensure_inputs
        rm -rf "${HERE}/out"
        mkdir -p "${HERE}/out"
        build "${HERE}/out"
        cp "${HERE}/out/${P}.manifest.tsv" "${HERE}/manifest.tsv"
        log "wrote ${HERE}/out ($(du -sh "${HERE}/out" | cut -f1)); compare with SHA256SUMS:"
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
