#!/usr/bin/env bash
# Called by `tar --to-command` once per member of the streamed Ensembl VEP cache tarball, with the
# member's bytes on stdin and its name in TAR_FILENAME. Keeps a member only if it is
#   - a top-level file of homo_sapiens/<ver>/ (info.txt, chr_synonyms.txt, ...), or
#   - a non-bin file in a panel chromosome dir (all_vars.gz and its index; sliced later), or
#   - a panel 1 Mb bin file (<start>-<end>.gz / <start>-<end>_reg.gz) listed in KEEP_BINS.
# Everything else is drained to /dev/null. The tarball is untrusted: the output path is rebuilt
# from regex-validated parts, never taken from the member name as is.
# Env: DEST (output dir), CACHE_VER (e.g. 113_GRCh38), PANEL_CHRS (space-separated, bare names),
#      KEEP_BINS (file: one "<chr>/<bin file name>" per line).
set -euo pipefail
name="${TAR_FILENAME:-}"
drain() { cat > /dev/null; exit 0; }
[[ "${TAR_FILETYPE:-f}" == "f" ]] || drain
prefix="homo_sapiens/${CACHE_VER}/"
[[ "${name}" == "${prefix}"* ]] || drain
rel="${name#"${prefix}"}"

if [[ "${rel}" =~ ^([A-Za-z0-9_.-]+)$ ]]; then
    out="${DEST}/${BASH_REMATCH[1]}"
elif [[ "${rel}" =~ ^([A-Za-z0-9_]+)/([A-Za-z0-9_.-]+)$ ]]; then
    chr="${BASH_REMATCH[1]}" file="${BASH_REMATCH[2]}"
    case " ${PANEL_CHRS} " in *" ${chr} "*) ;; *) drain ;; esac
    if [[ "${file}" =~ ^[0-9]+-[0-9]+(_reg)?\.gz$ ]]; then
        grep -qxF "${chr}/${file}" "${KEEP_BINS}" || drain
    fi
    mkdir -p "${DEST}/${chr}"
    out="${DEST}/${chr}/${file}"
else
    drain
fi
[[ "${out}" != *..* ]] || drain
cat > "${out}"
