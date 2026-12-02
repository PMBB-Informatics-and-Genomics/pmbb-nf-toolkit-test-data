#!/usr/bin/env bash
# Writes sources.tsv (path, size, md5) for every cache file build.sh fetches, from the S3 listing
# of the nf-core annotation-cache mirror (single-part uploads, so the S3 ETag is the file's MD5).
# Run once when re-cutting for a new VEP release; commit the result. build.sh checks against it.
# Usage: pin_sources.sh <bucket base url> <key prefix> <keep_bins file> <panel chrs> > sources.tsv
set -euo pipefail
export LC_ALL=C
base="$1" prefix="$2" keep_bins="$3" panel_chrs="$4"
{
    echo "info.txt"
    echo "chr_synonyms.txt"
    cat "${keep_bins}"
    for c in ${panel_chrs}; do echo "${c}/all_vars.gz"; echo "${c}/all_vars.gz.csi"; done
} | sort | while read -r rel; do
    key="${prefix}/${rel}"
    xml="$(curl -sSf "${base}/?list-type=2&prefix=${key}")"
    line="$(printf '%s' "${xml}" | grep -oE "<Key>${key//./\\.}</Key><LastModified>[^<]*</LastModified><ETag>[^<]*</ETag><Size>[0-9]+" || true)"
    [[ -n "${line}" ]] || { echo "not found in mirror: ${key}" >&2; exit 1; }
    etag="$(printf '%s' "${line}" | sed -E 's/.*<ETag>(&quot;|")?([0-9a-f]+)(&quot;|")?<\/ETag>.*/\2/')"
    size="$(printf '%s' "${line}" | sed -E 's/.*<Size>([0-9]+)$/\1/')"
    [[ "${etag}" =~ ^[0-9a-f]{32}$ ]] || { echo "multipart or odd ETag for ${key}: ${etag}" >&2; exit 1; }
    printf '%s\t%s\t%s\n' "${rel}" "${size}" "${etag}"
done
