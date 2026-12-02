#!/usr/bin/env bash
# One streaming pass over the Ensembl VEP cache tarball (about 23 GB, never written to disk):
#   - checks the BSD `sum` of the downloaded bytes against Ensembl's CHECKSUMS value,
#   - writes the full member listing (tar -tv) for provenance,
#   - keeps only the members scripts/tar_member.sh selects (panel bins, top-level files,
#     all_vars.gz + index of the panel chromosomes).
# Usage: stream_cache.sh <url> <expected "sum" output> <cache version> <keep_bins file> <panel chrs> <dest dir>
# dest must not exist; it is created via <dest>.part and renamed on success.
set -euo pipefail
export LC_ALL=C
url="$1" expected_sum="$2" cache_ver="$3" keep_bins="$4" panel_chrs="$5" dest="$6"
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
part="${dest}.part"
rm -rf "${part}"
mkdir -p "${part}/homo_sapiens/${cache_ver}"
fifo_sum="${part}/fifo.sum" fifo_list="${part}/fifo.list"
mkfifo "${fifo_sum}" "${fifo_list}"
sum -r < "${fifo_sum}" > "${part}/download.sum" &
pid_sum=$!
gzip -dc < "${fifo_list}" | tar -tvf - --numeric-owner > "${part}/tar_listing.txt" &
pid_list=$!

curl -sSfL --retry 5 --retry-delay 30 "${url}" \
    | tee "${fifo_sum}" "${fifo_list}" \
    | gzip -dc \
    | DEST="${part}/homo_sapiens/${cache_ver}" CACHE_VER="${cache_ver}" PANEL_CHRS="${panel_chrs}" \
      KEEP_BINS="${keep_bins}" tar -xf - --to-command="bash ${here}/tar_member.sh"
wait "${pid_sum}" "${pid_list}"
rm -f "${fifo_sum}" "${fifo_list}"

got="$(awk '{print $1" "$2}' "${part}/download.sum")"
if [[ "${got}" != "${expected_sum}" ]]; then
    echo "checksum mismatch: got '${got}', Ensembl CHECKSUMS says '${expected_sum}'" >&2
    exit 1
fi
mv "${part}" "${dest}"
