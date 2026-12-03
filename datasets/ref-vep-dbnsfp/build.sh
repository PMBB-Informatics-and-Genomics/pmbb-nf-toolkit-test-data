#!/usr/bin/env bash
# REF_VEP_DBNSFP: cut a dbNSFP GRCh38 download down to the region panel (R1-R7) and write it in
# the single bgzipped, tabix-indexed layout the VEP dbNSFP plugin reads. BUILD_PLAN step 10
# ("instructions only").
#
# dbNSFP (academic branch) is CC BY-NC-ND 4.0 and needs a registered download, so this repo never
# publishes dbNSFP data or a slice of it. Run this script yourself; see DOWNLOAD.md.
#
#   build.sh [options] dbNSFP<version>.zip     the provider's zip (per-chromosome variant files);
#                                              read in place, only chr1/2/10/19/22 are scanned
#   build.sh [options] <VEP-ready file>.gz     a bgzipped + tabix-indexed dbNSFP file (e.g. one you
#                                              made with the plugin's recipe, or the provider's
#                                              VEP-ready file for 5.x), local path or URL
# Options:
#   --sites VCF   also keep only rows whose CHROM+POS is a site in VCF (e.g. the core genotype
#                 fixture core_1kg_hg38_panel.vcf.gz); sites outside R1-R7 are ignored
#   --regions BED use this BED (chr-prefixed, 0-based starts) instead of the region panel
#                 datasets/_common/regions.bed, e.g. one region only
#   --out DIR     output directory (default: out/ next to this script; replaced if it exists)
#
# Output (out/): dbNSFP<version>_grch38.panel.gz + .tbi (from a zip) or <input name>.panel.gz
# + .tbi, with the input's header line, all its columns and its chromosome naming (dbNSFP uses
# bare names: 1, 2, ...), sorted by position and indexed with tabix -s 1 -b 2 -e 2 (GRCh38
# columns); BUILD_INFO.tsv; CONTENT_SHA256 (sha256 of the decompressed text).
#
# Needs the nftk-test-data conda env (datasets/_common/environment.yml): python, tabix, bgzip,
# bcftools.
set -euo pipefail
export LC_ALL=C

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
COMMON="$(cd "${HERE}/../_common" && pwd)"
REGIONS_BED="${COMMON}/regions.bed"
IDX_CACHE="${COMMON}/cache/vep-dbnsfp/idx"   # remote .tbi files land here (gitignored)

log() { printf '[ref-vep-dbnsfp] %s\n' "$*" >&2; }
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
if ((${#INPUTS[@]} != 1)); then
    usage >&2
    exit 2
fi
for t in python3 tabix bgzip bcftools sha256sum; do
    command -v "$t" >/dev/null || die "$t not on PATH (activate the nftk-test-data env)"
done
[[ -s "${REGIONS_BED}" ]] || die "missing ${REGIONS_BED}"

is_url() { [[ "$1" =~ ^(https?|ftp):// ]]; }
abspath() { if is_url "$1"; then printf '%s\n' "$1"; else printf '%s/%s\n' "$(cd "$(dirname "$1")" && pwd)" "$(basename "$1")"; fi; }

IN="$(abspath "${INPUTS[0]}")"
if ! is_url "${IN}"; then [[ -s "${IN}" ]] || die "no such file: ${IN}"; fi
[[ -z "${SITES}" ]] || { SITES="$(abspath "${SITES}")"; [[ -s "${SITES}" ]] || die "no such file: ${SITES}"; }

rm -rf "${OUT}"
mkdir -p "${OUT}"
TMP="$(mktemp -d "${OUT}/.tmp.XXXXXX")"
trap 'rm -rf "${TMP}"' EXIT

# regions.bed is chr-prefixed; dbNSFP uses bare names. regions_for <prefix to strip, or "">
regions_for() { awk -v OFS='\t' -v s="$1" '{c=$1; if (s != "") sub("^" s, "", c); print c, $2, $3}' "${REGIONS_BED}"; }
# Stream a dbNSFP table: write its first line to the file named by hdr=, keep data rows whose
# col1/col2 fall in the BED file given first (0-based starts).
in_regions() {
    awk -F '\t' -v hdr="$1" 'NR==FNR {n++; rc[n]=$1; rs[n]=$2; re[n]=$3; next}
        FNR==1 {print > hdr; next}
        {for (i = 1; i <= n; i++) if ($1 == rc[i] && $2 > rs[i] && $2 <= re[i]) {print; next}}' "$2" -
}

if [[ "${IN}" == *.zip ]]; then
    is_url "${IN}" && die "download the zip first; only VEP-ready .gz files can be read by URL"
    ver="$(basename "${IN}" .zip)"; ver="${ver#dbNSFP}"
    dest="${OUT}/dbNSFP${ver}_grch38.panel.gz"
    regions_for chr > "${TMP}/regions.bed"
    # Zip contents are untrusted data: list and stream members with python -I (no unzip to disk).
    python3 -I -c 'import sys, zipfile; print("\n".join(zipfile.ZipFile(sys.argv[1]).namelist()))' "${IN}" \
        > "${TMP}/members.txt"
    : > "${TMP}/rows.tsv"
    header=""
    mapfile -t chroms < <(cut -f 1 "${TMP}/regions.bed" | sort -u)
    for c in "${chroms[@]}"; do
        m="$(grep -E "_variant\.chr${c}\.gz$" "${TMP}/members.txt" || true)"
        [[ -n "$m" && "$(wc -l <<< "$m")" -eq 1 ]] || die "expected one *_variant.chr${c}.gz in the zip, found: ${m:-none}"
        log "scanning ${m}"
        python3 -I -c 'import sys, zipfile, shutil; shutil.copyfileobj(zipfile.ZipFile(sys.argv[1]).open(sys.argv[2]), sys.stdout.buffer, 1 << 20)' \
            "${IN}" "$m" | bgzip -dc | in_regions "${TMP}/hdr.tsv" "${TMP}/regions.bed" \
            | sort -t "$(printf '\t')" -k 2,2n >> "${TMP}/rows.tsv"
        h="$(cat "${TMP}/hdr.tsv")"
        [[ "$h" == "#chr"* ]] || die "${m}: first line is not a dbNSFP header (#chr ...)"
        [[ -z "${header}" || "${header}" == "$h" ]] || die "${m}: header differs from the other chromosomes"
        header="$h"
    done
    { printf '%s\n' "${header}"; cat "${TMP}/rows.tsv"; } > "${TMP}/slice.tsv"
    rm -f "${TMP}/rows.tsv"
    strip="chr"
else
    name="$(basename "${IN}")"; name="${name%.gz}"; name="${name%.bgz}"
    dest="${OUT}/${name}.panel.gz"
    if ! is_url "${IN}"; then
        [[ -s "${IN}.tbi" || -s "${IN}.csi" ]] || die "${IN} has no .tbi/.csi index (tabix -s 1 -b 2 -e 2 ${IN})"
    fi
    mkdir -p "${IDX_CACHE}"
    first="$(cd "${IDX_CACHE}" && tabix -l "${IN}" | head -n 1)"
    if [[ "${first}" == chr* ]]; then strip=""; else strip="chr"; fi
    regions_for "${strip}" > "${TMP}/regions.bed"
    log "slicing $(basename "${IN}") to R1-R7"
    (cd "${IDX_CACHE}" && tabix -h -R "${TMP}/regions.bed" "${IN}") > "${TMP}/slice.tsv"
    [[ "$(head -n 1 "${TMP}/slice.tsv")" == "#chr"* ]] || die "input has no dbNSFP header line (#chr ...)"
fi

if [[ -n "${SITES}" ]]; then
    bcftools query -f '%CHROM\t%POS\n' "${SITES}" \
        | awk -v OFS='\t' -v s="${strip}" '{c=$1; if (s != "") sub("^" s, "", c); print c, $2}' > "${TMP}/sites.tsv"
    awk -F '\t' 'NR==FNR {keep[$1 FS $2]=1; next} /^#/ || (($1 FS $2) in keep)' \
        "${TMP}/sites.tsv" "${TMP}/slice.tsv" > "${TMP}/slice.sites.tsv"
    mv "${TMP}/slice.sites.tsv" "${TMP}/slice.tsv"
fi
n="$(grep -vc '^#' "${TMP}/slice.tsv" || true)"
((n > 0)) || die "no dbNSFP rows inside the panel: wrong genome build or chromosome names?"
bgzip -c "${TMP}/slice.tsv" > "${dest}"
tabix -f -s 1 -b 2 -e 2 "${dest}"
log "  ${n} rows -> $(basename "${dest}")"

{
    printf 'key\tvalue\n'
    if is_url "${IN}"; then printf 'input\t%s\n' "${IN}"; else printf 'input\t%s\n' "$(basename "${IN}")"; fi
    if [[ "${REGIONS_BED}" == "${COMMON}/regions.bed" ]]; then
        printf 'regions\tdatasets/_common/regions.bed (R1-R7)\n'
    else
        printf 'regions\t%s\n' "$(basename "${REGIONS_BED}")"
    fi
    printf 'sites\t%s\n' "$([[ -n "${SITES}" ]] && basename "${SITES}" || echo none)"
} > "${OUT}/BUILD_INFO.tsv"
printf 'file\trows\tcontent_sha256\n%s\t%s\t%s\n' "$(basename "${dest}")" "${n}" \
    "$(sha256sum < "${TMP}/slice.tsv" | cut -d' ' -f1)" > "${OUT}/CONTENT_SHA256"
log "done: ${OUT}"
