#!/usr/bin/env bash
# REF_VEP_CACHE: the Ensembl VEP 113 GRCh38 indexed offline cache (homo_sapiens/113_GRCh38),
# cut down to the region panel (datasets/_common/regions.bed, R1-R7 = eleven whole 1 Mb cache
# bins). BUILD_PLAN step 7; decisions in docs/DECISIONS.md (REF_VEP_CACHE entries).
#
#   build.sh                 build into out/ (removes any old out/ first)
#   build.sh --verify        build into a temp dir and compare against the committed SHA256SUMS
#   build.sh --check         run VEP 113 (docker) --offline on the panel VCF with the built cache
#                            and write vep_check.md (needs docker and a built out/)
#   build.sh --from-ensembl  fill the source cache by streaming Ensembl's own 23 GB tarball
#                            instead of the mirror (slow: hours), then build. Use it to re-check
#                            that the mirror matches Ensembl; sources.tsv MD5s must still match.
#
# Needs the nftk-test-data conda env (datasets/_common/environment.yml) on PATH; --check also
# needs docker. Source files are cached in datasets/_common/cache/vep_cache/ (gitignored).
#
# Output (out/, published as release ref-vep-cache-v<N>):
#   ref_vep_cache_113_GRCh38_panel.tar.gz   extracts to homo_sapiens/113_GRCh38/...; use it with
#                                           vep --offline --cache --dir_cache <dir> --cache_version 113
#   ref_vep_cache_113_GRCh38_panel.manifest.tsv   every file in the tarball: path, bytes, sha256, rows
set -euo pipefail
export LC_ALL=C TZ=UTC

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
COMMON="$(cd "${HERE}/../_common" && pwd)"
REGIONS_BED="${COMMON}/regions.bed"
CACHE="${COMMON}/cache/vep_cache"
SRC="${CACHE}/src"                       # verified source files + unfiltered all_vars slices
P="ref_vep_cache_113_GRCh38_panel"
MODE="${1:-build}"

# ---- pinned sources ----------------------------------------------------------------------
CACHE_VER="113_GRCh38"
# Canonical: Ensembl release 113 indexed VEP cache (BSD `sum` from Ensembl's CHECKSUMS file).
ENSEMBL_URL="https://ftp.ensembl.org/pub/release-113/variation/indexed_vep_cache/homo_sapiens_vep_113_GRCh38.tar.gz"
ENSEMBL_SUM="59827 24329938"
# Fetch route: nf-core annotation-cache (AWS Open Data), the same tarball extracted, so single
# files and remote tabix slices can be fetched. Every file is checked against sources.tsv (MD5).
MIRROR_BASE="https://annotation-cache.s3.eu-west-1.amazonaws.com"
MIRROR_PREFIX="vep_cache/${CACHE_VER}/homo_sapiens/${CACHE_VER}"
SOURCES_TSV="${HERE}/sources.tsv"
# VEP image for --check (release_113.4, pinned by digest)
VEP_IMAGE="ensemblorg/ensembl-vep:release_113.4@sha256:d46fbc66e5ee1c90184d0ea7c692c76984bd9a0c7607ae83d5f3cbdfcc95767a"
CORE_VCF="${HERE}/../core-1kg-hg38-panel-geno/out/core_1kg_hg38_panel.vcf.gz"
CORE_TAG="core-1kg-hg38-panel-geno-v1"
FASTA_DIR="${HERE}/../ref-grch38-fasta/out"
FASTA="ref_grch38_panel.fa.gz"
# all_vars rows dropped from the slice (DECISIONS: third-party IDs we don't redistribute)
DROP_ALLELE_STRINGS="COSMIC_MUTATION|HGMD_MUTATION"
# fixed mtime for every tar member (the Ensembl 113 cache build date)
TAR_MTIME="2024-09-06 00:00:00"

log() { printf '[ref-vep-cache] %s\n' "$*" >&2; }

# panel chromosomes (bare names, as in the cache) and the 1 Mb bin files covering regions.bed
panel_chrs() { cut -f1 "${REGIONS_BED}" | sed 's/^chr//' | sort -u | tr '\n' ' ' | sed 's/ $//'; }
keep_bins() {
    awk -F'\t' '{c=$1; sub(/^chr/,"",c)
        if ($2 % 1000000 || $3 % 1000000) { print "region not on 1 Mb bins: "$0 > "/dev/stderr"; exit 1 }
        for (b = $2/1e6; b < $3/1e6; b++) { s = sprintf("%d-%d", b*1000000+1, (b+1)*1000000)
            print c"/"s".gz"; print c"/"s"_reg.gz" } }' "${REGIONS_BED}" | sort
}
md5_of() { md5sum "$1" | cut -d' ' -f1; }
check_pinned() {  # <rel path> <file>: size + md5 must match sources.tsv
    local rel="$1" f="$2" want
    want="$(awk -F'\t' -v p="${rel}" '$1==p {print $2"\t"$3}' "${SOURCES_TSV}")"
    [[ -n "${want}" ]] || { log "not pinned in sources.tsv: ${rel}"; exit 1; }
    [[ "$(stat -c %s "${f}")	$(md5_of "${f}")" == "${want}" ]] || { log "size/md5 mismatch: ${rel}"; exit 1; }
}

# ---- fetch: fill ${SRC} once ---------------------------------------------------------------
fetch_mirror() {
    local part="${SRC}.part" d rel c url want got
    rm -rf "${part}"; d="${part}/homo_sapiens/${CACHE_VER}"; mkdir -p "${d}"
    # whole files: top-level metadata, the panel bins, the all_vars indexes
    { echo info.txt; echo chr_synonyms.txt; keep_bins
      for c in $(panel_chrs); do echo "${c}/all_vars.gz.csi"; done; } | while read -r rel; do
        mkdir -p "$(dirname "${d}/${rel}")"
        curl -sSfL --retry 5 --retry-delay 10 -o "${d}/${rel}" "${MIRROR_BASE}/${MIRROR_PREFIX}/${rel}"
        check_pinned "${rel}" "${d}/${rel}"
    done
    # all_vars.gz: only the panel regions, by remote tabix with the verified local index. The
    # remote file itself is checked by its ETag (= MD5 of the whole file) and size.
    for c in $(panel_chrs); do
        url="${MIRROR_BASE}/${MIRROR_PREFIX}/${c}/all_vars.gz"
        want="$(awk -F'\t' -v p="${c}/all_vars.gz" '$1==p {print $2" "$3}' "${SOURCES_TSV}")"
        got="$(curl -sSfI "${url}" | tr -d '\r"' | awk 'tolower($1)=="content-length:"{l=$2} tolower($1)=="etag:"{e=$2} END{print l" "e}')"
        [[ "${got}" == "${want}" ]] || { log "remote ${c}/all_vars.gz changed: ${got} != ${want}"; exit 1; }
        slice_all_vars "${url}##idx##${d}/${c}/all_vars.gz.csi" "${c}" "${d}/${c}/all_vars.panel.gz"
        rm -f "${d}/${c}/all_vars.gz.csi"
    done
    mv "${part}" "${SRC}"
}

fetch_ensembl() {
    local stream="${CACHE}/ensembl_stream" d rel c
    if [[ ! -d "${stream}" ]]; then
        keep_bins > "${CACHE}/keep_bins.txt"
        "${HERE}/scripts/stream_cache.sh" "${ENSEMBL_URL}" "${ENSEMBL_SUM}" "${CACHE_VER}" \
            "${CACHE}/keep_bins.txt" "$(panel_chrs)" "${stream}"
    fi
    rm -rf "${SRC}.part"; d="${SRC}.part/homo_sapiens/${CACHE_VER}"; mkdir -p "${d}"
    { echo info.txt; echo chr_synonyms.txt; keep_bins; } | while read -r rel; do
        mkdir -p "$(dirname "${d}/${rel}")"
        cp "${stream}/homo_sapiens/${CACHE_VER}/${rel}" "${d}/${rel}"
        check_pinned "${rel}" "${d}/${rel}"
    done
    for c in $(panel_chrs); do
        check_pinned "${c}/all_vars.gz" "${stream}/homo_sapiens/${CACHE_VER}/${c}/all_vars.gz"
        check_pinned "${c}/all_vars.gz.csi" "${stream}/homo_sapiens/${CACHE_VER}/${c}/all_vars.gz.csi"
        slice_all_vars "${stream}/homo_sapiens/${CACHE_VER}/${c}/all_vars.gz" "${c}" "${d}/${c}/all_vars.panel.gz"
    done
    mv "${SRC}.part" "${SRC}"
}

slice_all_vars() {  # <all_vars.gz (path or url##idx##csi)> <chr> <out .gz>: unfiltered panel rows
    local src="$1" c="$2" out="$3" region
    : > "${out%.gz}"
    awk -F'\t' -v c="chr${c}" '$1==c {print substr(c,4)":"$2+1"-"$3}' "${REGIONS_BED}" | sort -t: -k2,2n \
        | while read -r region; do tabix "${src}" "${region}" >> "${out%.gz}"; done
    bgzip -f "${out%.gz}"
}

ensure_src() {
    [[ -d "${SRC}" ]] && return 0
    mkdir -p "${CACHE}"
    if [[ "${FROM_ENSEMBL:-0}" == 1 ]]; then
        log "filling source cache from the Ensembl tarball (streams ~23 GB)"
        fetch_ensembl
    else
        log "filling source cache from the annotation-cache mirror (~20 MB of bins + tabix slices)"
        (cd "${CACHE}" && fetch_mirror)
    fi
}

# ---- build ------------------------------------------------------------------------------------
build() {
    local out="$1" w="$1/tmp" s="${SRC}/homo_sapiens/${CACHE_VER}" t c rel
    t="${w}/tree/homo_sapiens/${CACHE_VER}"
    mkdir -p "${t}"
    cp "${s}/info.txt" "${s}/chr_synonyms.txt" "${t}/"
    keep_bins | while read -r rel; do
        mkdir -p "$(dirname "${t}/${rel}")"
        cp "${s}/${rel}" "${t}/${rel}"
    done
    for c in $(panel_chrs); do
        # drop COSMIC / HGMD-PUBLIC rows; strip COSMIC synonyms from any remaining row (col 13)
        bgzip -dc "${s}/${c}/all_vars.panel.gz" \
            | awk -F'\t' -v OFS='\t' -v drop="^(${DROP_ALLELE_STRINGS})$" '
                $7 ~ drop { next }
                $13 != "." { n = split($13, a, "--"); keep = ""
                    for (i = 1; i <= n; i++) if (a[i] !~ /^COSMIC::/) keep = keep (keep == "" ? "" : "--") a[i]
                    $13 = (keep == "" ? "." : keep) }
                { print }' > "${w}/all_vars.${c}"
        if grep -qE 'COSMIC|COSV[0-9]|COSM[0-9]|HGMD' "${w}/all_vars.${c}"; then
            log "COSMIC/HGMD content left in chr ${c}"; exit 1
        fi
        bgzip -c "${w}/all_vars.${c}" > "${t}/${c}/all_vars.gz"
        tabix -f -C -s 1 -b 5 -e 5 "${t}/${c}/all_vars.gz"
    done

    # manifest: every file in the tarball (rows = data lines for all_vars)
    {
        printf 'path\tbytes\tsha256\trows\n'
        (cd "${w}/tree" && find . -type f -printf '%P\n' | sort) | while read -r rel; do
            local rows="."
            if [[ "${rel}" == */all_vars.gz ]]; then rows="$(bgzip -dc "${w}/tree/${rel}" | wc -l)"; fi
            printf '%s\t%s\t%s\t%s\n' "${rel}" "$(stat -c %s "${w}/tree/${rel}")" \
                "$(sha256sum "${w}/tree/${rel}" | cut -d' ' -f1)" "${rows}"
        done
    } > "${out}/${P}.manifest.tsv"

    tar -C "${w}/tree" --sort=name --format=gnu --owner=0 --group=0 --numeric-owner \
        --mode='u=rwX,go=rX' --mtime="${TAR_MTIME}" -cf - homo_sapiens \
        | gzip -n -6 > "${out}/${P}.tar.gz"
    rm -rf "${w}"
    (cd "${out}" && find . -type f ! -name SHA256SUMS -printf '%P\n' | sort | xargs -d '\n' sha256sum) > "${out}/SHA256SUMS"
    log "built: $(du -sh "${out}" | cut -f1) in ${out}"
}

# ---- check: VEP 113 offline on the panel VCF ---------------------------------------------------
check() {
    CHECK_TMP="$(mktemp -d)"; trap 'rm -rf "${CHECK_TMP}"' EXIT
    local w="${CHECK_TMP}"
    [[ -s "${HERE}/out/${P}.tar.gz" ]] || { log "build first"; exit 1; }
    command -v docker >/dev/null || { log "--check needs docker"; exit 1; }
    local vcf="${CORE_VCF}"
    if [[ ! -s "${vcf}" ]]; then
        log "core fixture not built locally; downloading ${CORE_TAG}"
        gh release download "${CORE_TAG}" --repo PMBB-Informatics-and-Genomics/pmbb-nf-toolkit-test-data \
            --pattern 'core_1kg_hg38_panel.vcf.gz*' --dir "${w}"
        vcf="${w}/core_1kg_hg38_panel.vcf.gz"
    fi
    mkdir -p "${w}/cache" "${w}/io" "${w}/fasta"
    tar -xzf "${HERE}/out/${P}.tar.gz" -C "${w}/cache"
    # sites only, regions R1-R7 (the backbone outside R6/R7 has no cache bins)
    awk -F'\t' '{print $1"\t"$2+1"\t"$3}' "${REGIONS_BED}" > "${w}/regions.txt"
    bcftools view --no-version -G -R "${w}/regions.txt" "${vcf}" -Ov -o "${w}/io/panel_sites.vcf"
    # panel FASTA (REF_GRCH38_FASTA) if built locally: turns on HGVSc/HGVSp. Optional.
    local fasta_label="-" fasta_args=()
    if [[ -s "${FASTA_DIR}/${FASTA}" ]]; then
        mkdir -p "${w}/fasta"
        cp "${FASTA_DIR}/${FASTA}" "${FASTA_DIR}/${FASTA}.fai" "${FASTA_DIR}/${FASTA}.gzi" "${w}/fasta/"
        fasta_label="${FASTA} (ref-grch38-fasta)"
        fasta_args=(--fasta "/fasta/${FASTA}")
    else
        log "no local ${FASTA}; running without --fasta (HGVS off)"
    fi
    chmod -R a+rwX "${w}"
    docker run --rm --network none -u "$(id -u):$(id -g)" \
        -v "${w}/cache:/cache:ro" -v "${w}/io:/io" -v "${w}/fasta:/fasta:ro" "${VEP_IMAGE}" \
        vep --offline --cache --dir_cache /cache --species homo_sapiens --assembly GRCh38 \
            --cache_version 113 --everything --fork 4 --no_stats "${fasta_args[@]}" \
            -i /io/panel_sites.vcf --tab -o /io/vep.tsv
    python3 -I "${HERE}/scripts/vep_check.py" "${w}/io/vep.tsv" "${w}/io/panel_sites.vcf" "${VEP_IMAGE}" \
        "${fasta_label}" > "${HERE}/vep_check.md"
    log "VEP check passed; report in vep_check.md"
}

case "${MODE}" in
    build)
        ensure_src
        rm -rf "${HERE}/out"; mkdir -p "${HERE}/out"
        build "${HERE}/out"
        ;;
    --from-ensembl)
        FROM_ENSEMBL=1
        if [[ -d "${SRC}" ]]; then mv "${SRC}" "${SRC}.mirror.$$"; fi
        ensure_src
        rm -rf "${HERE}/out"; mkdir -p "${HERE}/out"
        build "${HERE}/out"
        ;;
    --verify)
        ensure_src
        tmp="$(mktemp -d)"; trap 'rm -rf "${tmp}"' EXIT
        build "${tmp}"
        if diff "${HERE}/SHA256SUMS" "${tmp}/SHA256SUMS"; then
            log "verify OK: SHA256SUMS match"
        elif diff <(cut -f1-3 "${HERE}/out/${P}.manifest.tsv" 2>/dev/null) <(cut -f1-3 "${tmp}/${P}.manifest.tsv"); then
            log "verify: tarball bytes differ (gzip/tar version) but every file inside matches"; exit 1
        else
            log "verify FAILED"; exit 1
        fi
        ;;
    --check) check ;;
    *) log "usage: build.sh [--verify|--check|--from-ensembl]"; exit 2 ;;
esac
