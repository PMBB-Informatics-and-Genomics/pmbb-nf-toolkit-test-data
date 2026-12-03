#!/usr/bin/env bash
# REF_VEP_CADD: cut CADD v1.7 GRCh38 score files down to the region panel (R1-R7) for local use
# with the VEP CADD plugin. BUILD_PLAN step 10 ("instructions only").
#
# CADD is free for non-commercial use only and may not be redistributed, so this repo never
# publishes CADD data or a slice of it. Run this script yourself; see DOWNLOAD.md.
#
#   build.sh [options] SNV_FILE [INDEL_FILE]   slice files you downloaded (or their URLs)
#   build.sh [options] --remote                slice the pinned v1.7 files straight from the
#                                              CADD server with remote tabix (no full download)
# Options:
#   --sites VCF   also keep only rows whose CHROM+POS is a site in VCF (e.g. the core genotype
#                 fixture core_1kg_hg38_panel.vcf.gz); sites outside R1-R7 are ignored
#   --regions BED use this BED (chr-prefixed, 0-based starts) instead of the region panel
#                 datasets/_common/regions.bed, e.g. one region only
#   --out DIR     output directory (default: out/ next to this script; replaced if it exists)
#   --verify      after building, compare out/CONTENT_SHA256 with the committed CONTENT_SHA256
#                 (only meaningful with --remote and no --sites)
#
# Inputs must be bgzipped and tabix-indexed (.tbi next to the file, or on the server for URLs).
# Output (out/): <input name>.panel.tsv.gz + .tbi, same columns, header and chromosome naming
# as the input (CADD uses bare names: 1, 2, ...); BUILD_INFO.tsv; CONTENT_SHA256 (sha256 of the
# decompressed text of each slice, independent of the bgzip/htslib version).
#
# Needs the nftk-test-data conda env (datasets/_common/environment.yml): tabix, bgzip, bcftools.
set -euo pipefail
export LC_ALL=C

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
COMMON="$(cd "${HERE}/../_common" && pwd)"
REGIONS_BED="${COMMON}/regions.bed"
IDX_CACHE="${COMMON}/cache/vep-cadd/idx"   # remote .tbi files land here (gitignored)

# ---- pinned sources (CADD v1.7, GRCh38; score-only files, which is all the plugin reads) ----
CADD_BASE="https://krishna.gs.washington.edu/download/CADD/v1.7/GRCh38"
CADD_SNV_URL="${CADD_BASE}/whole_genome_SNVs.tsv.gz"
CADD_INDEL_URL="${CADD_BASE}/gnomad.genomes.r4.0.indel.tsv.gz"

log() { printf '[ref-vep-cadd] %s\n' "$*" >&2; }
die() { log "ERROR: $*"; exit 1; }
usage() { awk 'NR > 1 && !/^#/ {exit} NR > 1' "${BASH_SOURCE[0]}" | sed 's/^# \{0,1\}//'; }

SITES=""; OUT="${HERE}/out"; VERIFY=0; REMOTE=0; INPUTS=()
while (($#)); do
    case "$1" in
        --sites) SITES="${2:?--sites needs a file}"; shift 2 ;;
        --out) OUT="${2:?--out needs a directory}"; shift 2 ;;
        --regions) REGIONS_BED="${2:?--regions needs a file}"; shift 2 ;;
        --verify) VERIFY=1; shift ;;
        --remote) REMOTE=1; shift ;;
        -h|--help) usage; exit 0 ;;
        -*) die "unknown option $1 (see --help)" ;;
        *) INPUTS+=("$1"); shift ;;
    esac
done
if ((REMOTE)); then
    ((${#INPUTS[@]} == 0)) || die "--remote takes no input files"
    INPUTS=("${CADD_SNV_URL}" "${CADD_INDEL_URL}")
fi
if ((${#INPUTS[@]} == 0 || ${#INPUTS[@]} > 2)); then
    usage >&2
    exit 2
fi
for t in tabix bgzip bcftools sha256sum; do
    command -v "$t" >/dev/null || die "$t not on PATH (activate the nftk-test-data env)"
done
[[ -s "${REGIONS_BED}" ]] || die "missing ${REGIONS_BED}"

is_url() { [[ "$1" =~ ^(https?|ftp):// ]]; }
abspath() { if is_url "$1"; then printf '%s\n' "$1"; else printf '%s/%s\n' "$(cd "$(dirname "$1")" && pwd)" "$(basename "$1")"; fi; }

# Resolve inputs before any cd, and check local files have an index.
for i in "${!INPUTS[@]}"; do
    f="$(abspath "${INPUTS[$i]}")"
    if ! is_url "$f"; then
        [[ -s "$f" ]] || die "no such file: $f"
        [[ -s "$f.tbi" || -s "$f.csi" ]] || die "$f has no .tbi/.csi index (tabix -s 1 -b 2 -e 2 $f)"
    fi
    INPUTS[i]="$f"
done
[[ -z "${SITES}" ]] || { SITES="$(abspath "${SITES}")"; [[ -s "${SITES}" ]] || die "no such file: ${SITES}"; }

rm -rf "${OUT}"
mkdir -p "${OUT}" "${IDX_CACHE}"
TMP="$(mktemp -d "${OUT}/.tmp.XXXXXX")"
trap 'rm -rf "${TMP}"' EXIT

# tabix stores the index of a remote file in the working directory: run it from the cache.
tbx() { (cd "${IDX_CACHE}" && tabix "$@"); }

for f in "${INPUTS[@]}"; do
    name="$(basename "$f")"; name="${name%.gz}"; name="${name%.tsv}"
    dest="${OUT}/${name}.panel.tsv.gz"
    log "slicing ${name} to R1-R7"
    # Match the input's chromosome naming (CADD: bare numbers; regions.bed: chr-prefixed).
    first="$(tbx -l "$f" | head -n 1)"
    if [[ "${first}" == chr* ]]; then strip=""; else strip="chr"; fi
    awk -v OFS='\t' -v s="${strip}" '{c=$1; if (s != "") sub("^" s, "", c); print c, $2, $3}' \
        "${REGIONS_BED}" > "${TMP}/regions.bed"
    tbx -h -R "${TMP}/regions.bed" "$f" > "${TMP}/slice.tsv"
    if [[ -n "${SITES}" ]]; then
        bcftools query -f '%CHROM\t%POS\n' "${SITES}" \
            | awk -v OFS='\t' -v s="${strip}" '{c=$1; if (s != "") sub("^" s, "", c); print c, $2}' \
            > "${TMP}/sites.tsv"
        awk -F '\t' 'NR==FNR {keep[$1 FS $2]=1; next} /^#/ || (($1 FS $2) in keep)' \
            "${TMP}/sites.tsv" "${TMP}/slice.tsv" > "${TMP}/slice.sites.tsv"
        mv "${TMP}/slice.sites.tsv" "${TMP}/slice.tsv"
    fi
    n="$(grep -vc '^#' "${TMP}/slice.tsv" || true)"
    ((n > 0)) || die "no rows from ${name} inside the panel: wrong genome build or chromosome names?"
    bgzip -c "${TMP}/slice.tsv" > "${dest}"
    tabix -f -s 1 -b 2 -e 2 "${dest}"
    printf '%s\t%s\t%s\n' "$(basename "${dest}")" "${n}" "$(sha256sum < "${TMP}/slice.tsv" | cut -d' ' -f1)" \
        >> "${TMP}/content.tsv"
    log "  ${n} rows -> $(basename "${dest}")"
done

# Recorded inputs: a URL as given, a local file by name only (no local paths in outputs).
{
    printf 'key\tvalue\n'
    for f in "${INPUTS[@]}"; do
        if is_url "$f"; then printf 'input\t%s\n' "$f"; else printf 'input\t%s\n' "$(basename "$f")"; fi
    done
    if [[ "${REGIONS_BED}" == "${COMMON}/regions.bed" ]]; then
        printf 'regions\tdatasets/_common/regions.bed (R1-R7)\n'
    else
        printf 'regions\t%s\n' "$(basename "${REGIONS_BED}")"
    fi
    printf 'sites\t%s\n' "$([[ -n "${SITES}" ]] && basename "${SITES}" || echo none)"
} > "${OUT}/BUILD_INFO.tsv"
{ printf 'file\trows\tcontent_sha256\n'; sort "${TMP}/content.tsv"; } > "${OUT}/CONTENT_SHA256"

if ((VERIFY)); then
    if diff "${HERE}/CONTENT_SHA256" "${OUT}/CONTENT_SHA256"; then
        log "verify: content matches the committed CONTENT_SHA256"
    else
        die "verify: content differs from the committed CONTENT_SHA256"
    fi
fi
log "done: ${OUT}"
