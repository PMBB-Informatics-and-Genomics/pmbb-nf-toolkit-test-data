#!/usr/bin/env bash
# SYN_VEP_INPUT_VCF: public sites-only VCFs for the VEP pipeline's test input, in the legacy VEP
# input layout (input_prefix 'chromosome_', input_suffix '.info.vcf.gz', chunks_file,
# batches_file). Records are 1000G 30x sites (the shared 500-sample subset) plus ClinVar P/LP
# records, inside regions R1-R7 only (the ref-vep-cache-v1 bins), sampled per region and class
# with a fixed seed and enriched for coding variants. See PROVENANCE.md and docs/DECISIONS.md.
#
#   build.sh            build into out/ (removes any old out/ first)
#   build.sh --verify   build into a temp dir and compare against the committed SHA256SUMS
#   build.sh --check    run VEP 113 (docker) --offline --everything on out/ with ref-vep-cache-v1
#                       + ref-grch38-fasta-v1 and write vep_check.md (needs docker and out/)
#
# Needs the nftk-test-data conda env (datasets/_common/environment.yml) on PATH.
# Inputs:
#   - datasets/_common/cache/1kg_panel/1kGP_30x_panel500.vcf.gz (from _common/fetch_1kg_panel.sh,
#     which this script runs if the cache is missing)
#   - Ensembl 113 GTF (sha256-pinned; shared cache datasets/_common/cache/panel/)
#   - ClinVar GRCh38 20261122 P/LP records in the panel (remote tabix; content sha256-pinned),
#     cached in datasets/_common/cache/syn-vep-input/
#
# Output (out/):
#   chromosome_{1,2,10,19,22}.info.vcf.gz (+ .tbi)  sites-only VCFs, no INFO, IDs chr<N>_<POS>_<REF>_<ALT>
#   chromosome_list.txt   one chromosome number per line (chunks_file)
#   batches.tsv           <batch>\t<chunk>, one batch per chromosome (batches_file)
#   variants.tsv          every record with its region, source and class
#   summary.tsv           per-region counts by class, and the pools they were drawn from
#   SHA256SUMS
set -euo pipefail
export LC_ALL=C

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
COMMON="$(cd "${HERE}/../_common" && pwd)"
DATASETS="$(cd "${HERE}/.." && pwd)"
CACHE="${COMMON}/cache/syn-vep-input"
REGIONS_BED="${COMMON}/regions.bed"
KG_VCF="${COMMON}/cache/1kg_panel/1kGP_30x_panel500.vcf.gz"
GH_REPO="PMBB-Informatics-and-Genomics/pmbb-nf-toolkit-test-data"
MODE="${1:-build}"

SEED="nftk-syn-vep-input-v1"
CHROMS=(1 2 10 19 22)
declare -A CONTIG_LEN=([1]=248956422 [2]=242193529 [10]=133797422 [19]=58617616 [22]=50818468)

# ---- pinned sources -------------------------------------------------------------------------
GTF_URL="https://ftp.ensembl.org/pub/release-113/gtf/homo_sapiens/Homo_sapiens.GRCh38.113.gtf.gz"
GTF="${COMMON}/cache/panel/Homo_sapiens.GRCh38.113.gtf.gz"
GTF_SHA256="62f1709b40e083ce9d4cdc64a86b5ffec2c5d5371434bb7095c74dc89079c466"
CLINVAR_DATE="20261122"
CLINVAR_URL="https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/archive_2.0/2026/clinvar_${CLINVAR_DATE}.vcf.gz"
# sha256 of the extracted P/LP table (chrom pos ref alt id clnsig mc; 3,604 rows)
CLINVAR_TSV="${CACHE}/clinvar_${CLINVAR_DATE}.plp.panel.tsv"
CLINVAR_TSV_SHA256="4726d70e7898a84ddf60fcab0870b074a26122bf29cad93b92878f60bbf97b49"
# --check: VEP image and the releases it runs against (files checked against their SHA256SUMS)
VEP_IMAGE="ensemblorg/ensembl-vep:release_113.4@sha256:d46fbc66e5ee1c90184d0ea7c692c76984bd9a0c7607ae83d5f3cbdfcc95767a"

log() { printf '[syn-vep-input] %s\n' "$*" >&2; }

check_sha() {  # file expected
    local got
    got="$(sha256sum "$1" | cut -d' ' -f1)"
    [[ "${got}" == "$2" ]] || { log "checksum mismatch for $1 (got ${got}, want $2)"; return 1; }
}

ensure_inputs() {
    if [[ ! -s "${KG_VCF}" ]]; then
        log "shared 1000G subset missing; running _common/fetch_1kg_panel.sh (about 10 min)"
        "${COMMON}/fetch_1kg_panel.sh"
    fi
    if [[ ! -s "${GTF}" ]]; then
        log "downloading Ensembl 113 GTF"
        mkdir -p "$(dirname "${GTF}")"
        curl -fsSL --retry 3 -o "${GTF}.part" "${GTF_URL}"
        mv "${GTF}.part" "${GTF}"
    fi
    check_sha "${GTF}" "${GTF_SHA256}"
    if [[ ! -s "${CLINVAR_TSV}" ]]; then
        log "slicing ClinVar ${CLINVAR_DATE} P/LP records to the panel (remote tabix)"
        mkdir -p "${CACHE}/idx"
        # ClinVar uses bare chromosome names
        sed 's/^chr//' "${REGIONS_BED}" | awk -F'\t' '{print $1"\t"$2+1"\t"$3}' > "${CACHE}/regions_nochr.txt"
        # bcftools saves the remote .tbi in the working directory: keep it in the cache
        (cd "${CACHE}/idx" &&
            bcftools view --no-version -R "${CACHE}/regions_nochr.txt" --regions-overlap pos \
                -i 'INFO/CLNSIG~"Pathogenic" || INFO/CLNSIG~"Likely_pathogenic"' -Ou "${CLINVAR_URL}" \
            | bcftools query -f 'chr%CHROM\t%POS\t%REF\t%ALT\t%ID\t%INFO/CLNSIG\t%INFO/MC\n' \
            | sort -k1,1 -k2,2n -k3,3 -k4,4 -u > "${CLINVAR_TSV}.part")
        mv "${CLINVAR_TSV}.part" "${CLINVAR_TSV}"
    fi
    check_sha "${CLINVAR_TSV}" "${CLINVAR_TSV_SHA256}"
}

build() {
    local out="$1" w="$1/tmp" c
    mkdir -p "${w}"
    awk -F'\t' '{print $1"\t"$2+1"\t"$3}' "${REGIONS_BED}" > "${w}/regions.txt"

    # -- exons of Ensembl 113 protein-coding transcripts, +-50 bp, merged, inside R1-R7 ---------
    gzip -dc "${GTF}" \
        | awk -F'\t' -v OFS='\t' '$3=="exon" && $9 ~ /transcript_biotype "protein_coding"/ {
              s = $4 - 51; if (s < 0) s = 0; print "chr" $1, s, $5 + 50 }' \
        | sort -k1,1 -k2,2n | bedtools merge > "${w}/exon50.bed"
    bedtools intersect -a "${w}/exon50.bed" -b "${REGIONS_BED}" | sort -k1,1 -k2,2n > "${w}/exon50.panel.bed"

    # -- 1000G records: POS in R1-R7, no symbolic ALTs, AC>0 in the 500 samples ------------------
    bcftools view --no-version -G -R "${w}/regions.txt" --regions-overlap pos -e 'ALT~"<"' -c1 -Ou "${KG_VCF}" \
        | bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\n' | sort -u > "${w}/kg.tsv"

    # -- seeded selection per region and class --------------------------------------------------
    python3 -I "${HERE}/scripts/select_variants.py" "${REGIONS_BED}" "${w}/exon50.panel.bed" \
        "${w}/kg.tsv" "${CLINVAR_TSV}" "${SEED}" "${w}"

    # -- one sites-only VCF per chromosome -----------------------------------------------------
    : > "${out}/batches.tsv"
    : > "${out}/chromosome_list.txt"
    for c in "${CHROMS[@]}"; do
        { printf '##fileformat=VCFv4.2\n'
          printf '##contig=<ID=chr%s,length=%s,assembly=GRCh38>\n' "${c}" "${CONTIG_LEN[${c}]}"
          printf '##source=pmbb-nf-toolkit-test-data syn-vep-input (1000G 30x + ClinVar %s; sites only)\n' "${CLINVAR_DATE}"
          printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'
          awk -F'\t' -v OFS='\t' -v c="chr${c}" 'NR > 1 && $2 == c {print $2, $3, $1, $4, $5, ".", ".", "."}' \
              "${w}/records.tsv"
        } | bgzip -c > "${out}/chromosome_${c}.info.vcf.gz"
        tabix -p vcf "${out}/chromosome_${c}.info.vcf.gz"
        printf '%s\n' "${c}" >> "${out}/chromosome_list.txt"
        printf '%s\t%s\n' "${c}" "${c}" >> "${out}/batches.tsv"
    done
    cp "${w}/records.tsv" "${out}/variants.tsv"
    cp "${w}/summary.tsv" "${out}/summary.tsv"

    # -- checks --------------------------------------------------------------------------------
    local n_vcf n_tsv n_out
    n_vcf="$(for c in "${CHROMS[@]}"; do bcftools view -H "${out}/chromosome_${c}.info.vcf.gz"; done | wc -l)"
    n_tsv="$(($(wc -l < "${out}/variants.tsv") - 1))"
    [[ "${n_vcf}" -eq "${n_tsv}" ]] || { log "VCF records (${n_vcf}) != variants.tsv rows (${n_tsv})"; exit 1; }
    n_out="$(for c in "${CHROMS[@]}"; do
        bcftools view -H -T ^"${w}/regions.txt" --targets-overlap pos "${out}/chromosome_${c}.info.vcf.gz"; done | wc -l)"
    [[ "${n_out}" -eq 0 ]] || { log "${n_out} records outside R1-R7"; exit 1; }
    [[ -z "$(tail -n +2 "${out}/variants.tsv" | cut -f1 | sort | uniq -d)" ]] || { log "duplicate IDs"; exit 1; }

    rm -rf "${w}"
    (cd "${out}" && find . -type f ! -name SHA256SUMS -printf '%P\n' | sort | xargs -d '\n' sha256sum) > "${out}/SHA256SUMS"
}

# release_file <dataset dir name> <tag> <file> <dest dir>: echo the path of a file of another
# dataset, using its local out/ copy if it matches that dataset's committed SHA256SUMS, else
# downloading it from the release.
release_file() {
    local ds="$1" tag="$2" f="$3" dest="$4" want
    want="$(awk -v f="${f}" '$2==f {print $1}' "${DATASETS}/${ds}/SHA256SUMS")"
    [[ -n "${want}" ]] || { log "no ${f} line in ${ds}/SHA256SUMS"; exit 1; }
    if [[ -s "${DATASETS}/${ds}/out/${f}" ]] && check_sha "${DATASETS}/${ds}/out/${f}" "${want}" 2>/dev/null; then
        printf '%s\n' "${DATASETS}/${ds}/out/${f}"
        return
    fi
    if [[ ! -s "${dest}/${f}" ]]; then
        log "downloading ${f} from release ${tag}"
        gh release download "${tag}" --repo "${GH_REPO}" -p "${f}" -D "${dest}" --clobber
    fi
    check_sha "${dest}/${f}" "${want}"
    printf '%s\n' "${dest}/${f}"
}

check() {
    [[ -s "${HERE}/out/SHA256SUMS" ]] || { log "build first"; exit 1; }
    command -v docker >/dev/null || { log "--check needs docker"; exit 1; }
    CHECK_TMP="$(mktemp -d)"; trap 'rm -rf "${CHECK_TMP}"' EXIT
    local w="${CHECK_TMP}" tgz fa f c
    mkdir -p "${w}/cache" "${w}/io" "${w}/fasta" "${CACHE}/releases"
    tgz="$(release_file ref-vep-cache ref-vep-cache-v1 ref_vep_cache_113_GRCh38_panel.tar.gz "${CACHE}/releases")"
    tar -xzf "${tgz}" -C "${w}/cache"
    for f in ref_grch38_panel.fa.gz ref_grch38_panel.fa.gz.fai ref_grch38_panel.fa.gz.gzi; do
        fa="$(release_file ref-grch38-fasta ref-grch38-fasta-v1 "${f}" "${CACHE}/releases")"
        cp "${fa}" "${w}/fasta/"
    done
    # all chromosomes in one input file, in the order of chromosome_list.txt
    { bcftools view -h "${HERE}/out/chromosome_1.info.vcf.gz" | grep -v '^##contig\|^#CHROM'
      for c in "${CHROMS[@]}"; do printf '##contig=<ID=chr%s,length=%s,assembly=GRCh38>\n' "${c}" "${CONTIG_LEN[${c}]}"; done
      printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'
      for c in "${CHROMS[@]}"; do bcftools view -H "${HERE}/out/chromosome_${c}.info.vcf.gz"; done
    } > "${w}/io/input.vcf"
    # REF alleles against the panel FASTA (chr-prefixed, same as the input)
    bcftools norm --no-version -c e -f "${w}/fasta/ref_grch38_panel.fa.gz" -Ou "${w}/io/input.vcf" > /dev/null \
        || { log "REF mismatch against ref_grch38_panel.fa.gz"; exit 1; }
    chmod -R a+rwX "${w}"
    docker run --rm --network none -u "$(id -u):$(id -g)" \
        -v "${w}/cache:/cache:ro" -v "${w}/io:/io" -v "${w}/fasta:/fasta:ro" "${VEP_IMAGE}" \
        vep --offline --cache --dir_cache /cache --species homo_sapiens --assembly GRCh38 \
            --cache_version 113 --everything --fork 4 --no_stats --fasta /fasta/ref_grch38_panel.fa.gz \
            -i /io/input.vcf --tab -o /io/vep.tsv --warning_file /io/vep_warnings.txt
    python3 -I "${HERE}/scripts/vep_check.py" "${w}/io/vep.tsv" "${HERE}/out/variants.tsv" \
        "${w}/io/vep_warnings.txt" "${VEP_IMAGE}" > "${HERE}/vep_check.md"
    log "VEP check passed; report in vep_check.md"
}

case "${MODE}" in
    build)
        ensure_inputs
        rm -rf "${HERE}/out"
        mkdir -p "${HERE}/out"
        build "${HERE}/out"
        log "done: $(($(wc -l < "${HERE}/out/variants.tsv") - 1)) records"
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
    --check) check ;;
    *) echo "usage: $0 [--verify|--check]" >&2; exit 2 ;;
esac
