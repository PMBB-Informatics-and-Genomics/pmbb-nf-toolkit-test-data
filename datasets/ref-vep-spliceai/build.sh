#!/usr/bin/env bash
# REF_VEP_SPLICEAI: cut the SpliceAI precomputed hg38 score VCFs down to the region panel (R1-R7)
# for local use with the VEP SpliceAI plugin. BUILD_PLAN step 10 ("instructions only").
#
# The precomputed scores are free for academic and not-for-profit use only, need an Illumina
# account to download and may not be redistributed, so this repo never publishes SpliceAI data
# or a slice of it. Run this script yourself; see DOWNLOAD.md.
#
#   build.sh [options] SNV_VCF [INDEL_VCF]
#       e.g. build.sh spliceai_scores.raw.snv.hg38.vcf.gz spliceai_scores.raw.indel.hg38.vcf.gz
# Options:
#   --sites VCF   also keep only records whose CHROM+POS is a site in VCF (e.g. the core genotype
#                 fixture core_1kg_hg38_panel.vcf.gz); sites outside R1-R7 are ignored
#   --regions BED use this BED (chr-prefixed, 0-based starts) instead of the region panel
#                 datasets/_common/regions.bed, e.g. one region only
#   --out DIR     output directory (default: out/ next to this script; replaced if it exists)
#
# Inputs must be bgzipped and indexed (tabix -p vcf). Output (out/): <input name>.panel.vcf.gz
# + .tbi for each input, same header (no bcftools command lines added) and chromosome naming as
# the input (Illumina's hg38 files use bare names: 1, 2, ...), records whose POS is in R1-R7;
# BUILD_INFO.tsv; CONTENT_SHA256 (sha256 of the decompressed VCF text).
#
# Needs the nftk-test-data conda env (datasets/_common/environment.yml): bcftools, tabix, bgzip.
set -euo pipefail
export LC_ALL=C

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
COMMON="$(cd "${HERE}/../_common" && pwd)"
REGIONS_BED="${COMMON}/regions.bed"

log() { printf '[ref-vep-spliceai] %s\n' "$*" >&2; }
die() { log "ERROR: $*"; exit 1; }
usage() { awk 'NR > 1 && !/^#/ {exit} NR > 1' "${BASH_SOURCE[0]}" | sed 's/^# \{0,1\}//'; }

SITES=""; OUT="${HERE}/out"; INPUTS=()
while (($#)); do
    case "$1" in
        --sites) SITES="${2:?--sites needs a file}"; shift 2 ;;
        --out) OUT="${2:?--out needs a directory}"; shift 2 ;;
        --regions) REGIONS_BED="${2:?--regions needs a file}"; shift 2 ;;
        -h|--help) usage; exit 0 ;;
        -*) die "unknown option $1 (see --help)" ;;
        *) INPUTS+=("$1"); shift ;;
    esac
done
if ((${#INPUTS[@]} == 0 || ${#INPUTS[@]} > 2)); then
    usage >&2
    exit 2
fi
for t in bcftools tabix bgzip sha256sum; do
    command -v "$t" >/dev/null || die "$t not on PATH (activate the nftk-test-data env)"
done
[[ -s "${REGIONS_BED}" ]] || die "missing ${REGIONS_BED}"

abspath() { printf '%s/%s\n' "$(cd "$(dirname "$1")" && pwd)" "$(basename "$1")"; }
for i in "${!INPUTS[@]}"; do
    f="$(abspath "${INPUTS[$i]}")"
    [[ -s "$f" ]] || die "no such file: $f"
    [[ -s "$f.tbi" || -s "$f.csi" ]] || die "$f has no .tbi/.csi index (tabix -p vcf $f)"
    INPUTS[i]="$f"
done
[[ -z "${SITES}" ]] || { SITES="$(abspath "${SITES}")"; [[ -s "${SITES}" ]] || die "no such file: ${SITES}"; }

rm -rf "${OUT}"
mkdir -p "${OUT}"
TMP="$(mktemp -d "${OUT}/.tmp.XXXXXX")"
trap 'rm -rf "${TMP}"' EXIT

for f in "${INPUTS[@]}"; do
    name="$(basename "$f")"; name="${name%.gz}"; name="${name%.vcf}"
    dest="${OUT}/${name}.panel.vcf.gz"
    log "slicing ${name} to R1-R7"
    # Match the input's chromosome naming (SpliceAI hg38: bare numbers; regions.bed: chr-prefixed).
    first="$(tabix -l "$f" | head -n 1)"
    if [[ "${first}" == chr* ]]; then strip=""; else strip="chr"; fi
    awk -v OFS='\t' -v s="${strip}" '{c=$1; if (s != "") sub("^" s, "", c); print c, $2, $3}' \
        "${REGIONS_BED}" > "${TMP}/regions.bed"
    targets=()
    if [[ -n "${SITES}" ]]; then
        bcftools query -f '%CHROM\t%POS\n' "${SITES}" \
            | awk -v OFS='\t' -v s="${strip}" '{c=$1; if (s != "") sub("^" s, "", c); print c, $2}' \
            | sort -u -k1,1 -k2,2n > "${TMP}/sites.tsv"
        targets=(-T "${TMP}/sites.tsv")
    fi
    # --regions-overlap pos: keep a record only if its POS is inside a region (as the panel does).
    bcftools view --no-version -R "${TMP}/regions.bed" --regions-overlap pos "${targets[@]}" \
        -Ov -o "${TMP}/slice.vcf" "$f"
    n="$(grep -vc '^#' "${TMP}/slice.vcf" || true)"
    ((n > 0)) || die "no records from ${name} inside the panel: wrong genome build or chromosome names?"
    bgzip -c "${TMP}/slice.vcf" > "${dest}"
    tabix -f -p vcf "${dest}"
    printf '%s\t%s\t%s\n' "$(basename "${dest}")" "${n}" "$(sha256sum < "${TMP}/slice.vcf" | cut -d' ' -f1)" \
        >> "${TMP}/content.tsv"
    log "  ${n} records -> $(basename "${dest}")"
done

{
    printf 'key\tvalue\n'
    for f in "${INPUTS[@]}"; do printf 'input\t%s\n' "$(basename "$f")"; done
    if [[ "${REGIONS_BED}" == "${COMMON}/regions.bed" ]]; then
        printf 'regions\tdatasets/_common/regions.bed (R1-R7)\n'
    else
        printf 'regions\t%s\n' "$(basename "${REGIONS_BED}")"
    fi
    printf 'sites\t%s\n' "$([[ -n "${SITES}" ]] && basename "${SITES}" || echo none)"
} > "${OUT}/BUILD_INFO.tsv"
{ printf 'file\trows\tcontent_sha256\n'; sort "${TMP}/content.tsv"; } > "${OUT}/CONTENT_SHA256"
log "done: ${OUT}"
