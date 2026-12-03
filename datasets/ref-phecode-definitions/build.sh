#!/usr/bin/env bash
# REF_PHECODE_DEFINITIONS: turn a phecode definition file you downloaded into the pipelines'
# pheno descriptions table (PHENO,DESCRIPTION,CATEGORY). BUILD_PLAN step 11 ("instructions only").
#
# PhecodeX has no licence, so this repo never publishes phecode definitions. See DOWNLOAD.md.
# CI uses the synthetic stand-in pheno_descriptions_categories.csv from syn-saige-extdata-pheno-v1
# (same header).
#
#   build.sh [--prefix STR] [--out DIR] FILE
#
#   FILE           phecodeX_R_labels.csv (PhecodeX) or pheinfo.rda (PheWAS R package, phecode 1.2)
#   --prefix STR   prepend STR to every PHENO (e.g. phe_), to match your phenotype column names
#   --out DIR      output directory (default: out/ next to this script; replaced if it exists)
#
# Output: <DIR>/<phecodeX|phecode12>.pheno_descriptions_categories.csv
# Needs the nftk-test-data conda env (datasets/_common/environment.yml): python3 (+ pyreadr for .rda).
set -euo pipefail
export LC_ALL=C

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
OUT="${HERE}/out"
PREFIX=""

log() { printf '[ref-phecode-definitions] %s\n' "$*" >&2; }
die() { log "ERROR: $*"; exit 1; }
usage() { sed -n '2,16p' "${BASH_SOURCE[0]}" | sed 's/^# \{0,1\}//' >&2; exit 2; }

while [[ $# -gt 0 ]]; do
    case "$1" in
        --prefix) [[ $# -ge 2 ]] || usage; PREFIX="$2"; shift 2 ;;
        --out)    [[ $# -ge 2 ]] || usage; OUT="$2"; shift 2 ;;
        -h|--help) usage ;;
        -*) die "unknown option $1" ;;
        *) break ;;
    esac
done
[[ $# -eq 1 ]] || usage
IN="$1"
[[ -s "${IN}" ]] || die "no such file: ${IN}"

case "$(basename "${IN}")" in
    phecodeX_R_labels.csv)    VOCAB="phecodeX" ;;
    pheinfo.rda|pheinfo.RData) VOCAB="phecode12" ;;
    *) die "expected phecodeX_R_labels.csv or pheinfo.rda, got $(basename "${IN}")" ;;
esac

rm -rf "${OUT}"
mkdir -p "${OUT}"
python3 -I "${HERE}/scripts/to_descriptions.py" "${IN}" \
    "${OUT}/${VOCAB}.pheno_descriptions_categories.csv" ${PREFIX:+"${PREFIX}"}
log "wrote ${OUT}/${VOCAB}.pheno_descriptions_categories.csv"
