#!/usr/bin/env bash
# REF_GRCH38_FASTA: Ensembl 113 GRCh38 primary-assembly sequence for the panel chromosomes
# (chr1, chr2, chr10, chr19, chr22), chr-prefixed, full-length contigs with everything outside
# the panel replaced by N. BUILD_PLAN step 6; decision in docs/DECISIONS.md.
#
#   build.sh            build into out/ (removes any old out/ first)
#   build.sh --verify   build into a temp dir and compare against the committed SHA256SUMS
#
# Needs the nftk-test-data conda env (datasets/_common/environment.yml) on PATH.
# Downloads (about 210 MB, checked against pinned sha256) are cached in
# datasets/_common/cache/ref_fasta/.
#
# Kept (unmasked) sequence: R1-R5 from datasets/_common/regions.bed, and the whole of chr22
# (R6, R7 and the HapMap3 backbone, which spans the chromosome). Contig lengths and
# coordinates are the real GRCh38 ones, so any panel VCF/BED/GTF lines up with it.
#
# Output (out/, published as release ref-grch38-fasta-v<N>), prefix ref_grch38_panel:
#   .fa.gz / .fa.gz.fai / .fa.gz.gzi   bgzipped FASTA + samtools faidx indexes
#   .unmasked.bed                      the intervals that carry real sequence
#   .manifest.tsv                      per-contig length, unmasked bp, sequence md5
#   SHA256SUMS
set -euo pipefail
export LC_ALL=C

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
COMMON="$(cd "${HERE}/../_common" && pwd)"
CACHE="${COMMON}/cache/ref_fasta"
REGIONS_BED="${COMMON}/regions.bed"
P="ref_grch38_panel"
MODE="${1:-build}"

# ---- pinned source: Ensembl release 113, GRCh38, unmasked ("dna") per-chromosome FASTA ----
ENSEMBL_BASE="https://ftp.ensembl.org/pub/release-113/fasta/homo_sapiens/dna"
CHROMS=(1 2 10 19 22)            # karyotypic order of the panel chromosomes
FULL_CHROMS=" chr22 "            # kept whole (backbone)
declare -A SHA256=(
    [1]=05d4d42ed292962055afb9774a1a29a691d7b285fd85dbf9069c050a273e0d3c
    [2]=c101aee8b217f7032d97b45b10c9a6472287375c629c0917f43d764166b774fa
    [10]=17a19a82c2777d41fba56fe0dfe3190995d0c8c24384d349ac44d9a21a70a510
    [19]=c6314bbffba1f32c35d8e7a4b4f1646cf1654982bec3f349db88d9e59c54933f
    [22]=974f97ac8ef7ffae971b63b47608feda327403be40c27e391ee4a1a78b800df5
)

log() { printf '[ref-grch38-fasta] %s\n' "$*" >&2; }
src_file() { printf '%s/Homo_sapiens.GRCh38.dna.chromosome.%s.fa.gz' "${CACHE}" "$1"; }

ensure_inputs() {
    mkdir -p "${CACHE}"
    local c f
    for c in "${CHROMS[@]}"; do
        f="$(src_file "${c}")"
        if [[ ! -s "${f}" ]]; then
            log "downloading Ensembl 113 chromosome ${c}"
            curl -sSfL --retry 3 -o "${f}.part" "${ENSEMBL_BASE}/$(basename "${f}")"
            mv "${f}.part" "${f}"
        fi
        echo "${SHA256[${c}]}  ${f}" | sha256sum -c --quiet - \
            || { log "sha256 mismatch for $(basename "${f}")"; exit 1; }
    done
}

build() {
    local out="$1" w="$1/tmp" c name len
    mkdir -p "${w}"
    : > "${w}/keep.bed"
    : > "${w}/genome.txt"
    for c in "${CHROMS[@]}"; do
        name="chr${c}"
        log "${name}"
        # Ensembl header '>22 dna:chromosome chromosome:GRCh38:22:1:50818468:1 REF' -> '>chr22'
        gzip -dc "$(src_file "${c}")" \
            | awk -v n="${name}" 'NR==1 {if ($0 !~ /^>/) exit 1; print ">" n; next} {print}' \
            > "${w}/${name}.fa"
        [[ "$(grep -c '^>' "${w}/${name}.fa")" -eq 1 ]] || { log "${name}: expected one sequence"; exit 1; }
        samtools faidx "${w}/${name}.fa"
        len="$(cut -f2 "${w}/${name}.fa.fai")"
        printf '%s\t%s\n' "${name}" "${len}" >> "${w}/genome.txt"
        if [[ "${FULL_CHROMS}" == *" ${name} "* ]]; then
            printf '%s\t0\t%s\n' "${name}" "${len}" > "${w}/${name}.keep.bed"
        else
            awk -F'\t' -v n="${name}" '$1==n {print $1"\t"$2"\t"$3}' "${REGIONS_BED}" \
                | sort -k2,2n > "${w}/${name}.keep.bed"
        fi
        cat "${w}/${name}.keep.bed" >> "${w}/keep.bed"
        printf '%s\t%s\n' "${name}" "${len}" > "${w}/${name}.genome"
        bedtools complement -i "${w}/${name}.keep.bed" -g "${w}/${name}.genome" > "${w}/${name}.mask.bed"
        bedtools maskfasta -fi "${w}/${name}.fa" -bed "${w}/${name}.mask.bed" -fo "${w}/${name}.masked.fa"
        rm -f "${w}/${name}.fa" "${w}/${name}.fa.fai"
    done
    for c in "${CHROMS[@]}"; do cat "${w}/chr${c}.masked.fa"; done | bgzip -c > "${out}/${P}.fa.gz"
    samtools faidx "${out}/${P}.fa.gz"     # writes .fai and .gzi
    cp "${w}/keep.bed" "${out}/${P}.unmasked.bed"

    check "${out}" "${w}"
    write_manifest "${out}" "${w}"
    rm -rf "${w}"
    (cd "${out}" && find . -type f ! -name SHA256SUMS -printf '%P\n' | sort | xargs -d '\n' sha256sum) > "${out}/SHA256SUMS"
}

# Sanity checks: contigs/lengths match Ensembl 113 GRCh38, every region of regions.bed is
# unmasked, and the bases outside the kept intervals are all N.
check() {
    local out="$1" w="$2"
    cmp -s <(cut -f1,2 "${out}/${P}.fa.gz.fai") "${w}/genome.txt" || { log "fai does not match source lengths"; exit 1; }
    if [[ -n "$(bedtools subtract -a <(cut -f1-3 "${REGIONS_BED}") -b "${out}/${P}.unmasked.bed")" ]]; then
        log "a panel region is masked"; exit 1
    fi
    local c name nonN
    for c in "${CHROMS[@]}"; do
        name="chr${c}"
        [[ "${FULL_CHROMS}" == *" ${name} "* ]] && continue
        nonN="$(awk -F'\t' '{print $1":"$2+1"-"$3}' "${w}/${name}.mask.bed" \
            | xargs samtools faidx "${out}/${P}.fa.gz" | grep -v '^>' | tr -d 'N\n' | wc -c)"
        [[ "${nonN}" -eq 0 ]] || { log "${name}: ${nonN} non-N bases outside the panel"; exit 1; }
    done
}

write_manifest() {
    local out="$1" name len
    {
        printf 'contig\tlength\tunmasked_bp\tnon_N_bp\tsequence_md5\n'
        while IFS=$'\t' read -r name len; do
            samtools faidx "${out}/${P}.fa.gz" "${name}" | grep -v '^>' | tr -d '\n' > "${out}/tmp/seq"
            printf '%s\t%s\t%s\t%s\t%s\n' "${name}" "${len}" \
                "$(awk -F'\t' -v n="${name}" '$1==n {s+=$3-$2} END {print s+0}' "${out}/${P}.unmasked.bed")" \
                "$(tr -d 'N' < "${out}/tmp/seq" | wc -c)" \
                "$(tr 'acgtn' 'ACGTN' < "${out}/tmp/seq" | md5sum | cut -d' ' -f1)"
        done < "${out}/tmp/genome.txt"
        printf 'content_sha256.fasta\t%s\n' "$(bgzip -dc "${out}/${P}.fa.gz" | sha256sum | cut -d' ' -f1)"
    } > "${out}/${P}.manifest.tsv"
    rm -f "${out}/tmp/seq"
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
