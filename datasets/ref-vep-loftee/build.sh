#!/usr/bin/env bash
# REF_VEP_LOFTEE: the GRCh38 data files LOFTEE (VEP LoF plugin, grch38 branch) reads, sliced to
# the region panel R1-R7, plus the plugin code at a pinned commit. BUILD_PLAN step 9.
#
#   build.sh                         build into out/ (removes any old out/ first)
#   build.sh --verify                build into a temp dir and compare against SHA256SUMS
#   build.sh --real-phylocsf FILE    build into tmp/real-phylocsf/ (gitignored) with the REAL
#                                    PhyloCSF database sliced from LOFTEE's loftee.sql(.gz)
#                                    (see DOWNLOAD.md). Local use only: never publish it.
#
# Needs the nftk-test-data conda env (datasets/_common/environment.yml) on PATH.
#
# Output (out/, published as release ref-vep-loftee-v<N>); file names are the ones LOFTEE's
# README uses, so the release can stand in for a loftee_db_GRCh38/ directory:
#   gerp_conservation_scores.homo_sapiens.GRCh38.bw   Ensembl 113 GERP (91 mammals), R1-R7 only
#   human_ancestor.fa.gz(.fai,.gzi)                   Ensembl 113 ancestral sequence, full-length
#                                                     contigs 1,2,10,19,22 (+ chr1..chr22 copies),
#                                                     N outside R1-R7
#   loftee.sql                                        PhyloCSF SQLite: SYNTHETIC scores, real
#                                                     Ensembl 113 coding-exon coordinates
#   loftee-grch38-<commit7>.tar.gz                    LOFTEE plugin code (Apache-2.0)
#   ref_vep_loftee.manifest.tsv                       counts + content hashes
#   SHA256SUMS
set -euo pipefail
export LC_ALL=C

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
COMMON="$(cd "${HERE}/../_common" && pwd)"
CACHE="${COMMON}/cache/loftee"
REGIONS_BED="${COMMON}/regions.bed"
MODE="${1:-build}"

# ---- pinned sources ---------------------------------------------------------------------------
E="https://ftp.ensembl.org/pub/release-113"
GERP_URL="${E}/compara/conservation_scores/91_mammals.gerp_conservation_score/gerp_conservation_scores.homo_sapiens.GRCh38.bw"
ANC_URL="${E}/fasta/ancestral_alleles/homo_sapiens_ancestor_GRCh38.tar.gz"
ANC_SUM="03961 841974"     # BSD `sum` from ${E}/fasta/ancestral_alleles/CHECKSUMS
ANC_SHA256="0cf6ba15f27ad01b612ecd9af3c7c71c44e15eb0ac6a6a257700c08104c7f826"
GTF_URL="${E}/gtf/homo_sapiens/Homo_sapiens.GRCh38.113.gtf.gz"
GTF_SUM="44004 62639"      # BSD `sum` from ${E}/gtf/homo_sapiens/CHECKSUMS
GTF_SHA256="62f1709b40e083ce9d4cdc64a86b5ffec2c5d5371434bb7095c74dc89079c466"
LOFTEE_REPO="https://github.com/konradjk/loftee.git"
LOFTEE_COMMIT="a46b502a68c812c8ae0c5a5721c0603fe81cae8d"   # head of branch grch38 (2022-02-24)
# GRCh38 lengths of the panel chromosomes (bare Ensembl names)
declare -A CHROM_LEN=([1]=248956422 [2]=242193529 [10]=133797422 [19]=58617616 [22]=50818468)
CHROMS=(1 2 10 19 22)
P="ref_vep_loftee"
PLUGIN_TGZ="loftee-grch38-${LOFTEE_COMMIT:0:7}.tar.gz"

log() { printf '[ref-vep-loftee] %s\n' "$*" >&2; }

fetch() {  # fetch URL DEST: download once into the cache
    local url="$1" dest="$2"
    [[ -s "${dest}" ]] && return 0
    mkdir -p "$(dirname "${dest}")"
    log "downloading ${url}"
    curl -fsSL --retry 5 -o "${dest}.part" "${url}"
    mv "${dest}.part" "${dest}"
}

check_sum() {  # check_sum FILE "SUM BLOCKS" SHA256 (Ensembl publishes BSD sums; sha256 pinned by us)
    local got
    got="$(sum "$1" | awk '{print $1, $2}')"
    [[ "${got}" == "$2" ]] || { log "checksum mismatch for $1: ${got} != $2"; exit 1; }
    echo "$3  $1" | sha256sum -c --quiet - || { log "sha256 mismatch for $1"; exit 1; }
}

ensure_inputs() {
    mkdir -p "${CACHE}"
    # Ensembl 113 GTF: reuse the shared panel copy if step 1 already fetched it.
    if [[ -s "${COMMON}/cache/panel/Homo_sapiens.GRCh38.113.gtf.gz" ]]; then
        GTF="${COMMON}/cache/panel/Homo_sapiens.GRCh38.113.gtf.gz"
    else
        GTF="${CACHE}/Homo_sapiens.GRCh38.113.gtf.gz"
        fetch "${GTF_URL}" "${GTF}"
    fi
    check_sum "${GTF}" "${GTF_SUM}" "${GTF_SHA256}"

    # Ensembl 113 ancestral sequence (822 MB tarball, fetched once; per-chromosome FASTA inside).
    ANC_TAR="${CACHE}/homo_sapiens_ancestor_GRCh38.tar.gz"
    fetch "${ANC_URL}" "${ANC_TAR}"
    check_sum "${ANC_TAR}" "${ANC_SUM}" "${ANC_SHA256}"

    # GERP: remote bigWig (12 GB) read by range requests, one bedGraph per region, cached.
    local chrom start end id
    while IFS=$'\t' read -r chrom start end id _; do
        local bg="${CACHE}/gerp_e113/${id}_${chrom}_${start}_${end}.bedGraph"
        [[ -s "${bg}" ]] && continue
        mkdir -p "${CACHE}/gerp_e113" "${CACHE}/udc"
        log "GERP ${id} ${chrom}:${start}-${end} (remote bigWig)"
        bigWigToBedGraph -udcDir="${CACHE}/udc" -chrom="${chrom#chr}" -start="${start}" \
            -end="${end}" "${GERP_URL}" "${bg}.part"
        mv "${bg}.part" "${bg}"
    done < "${REGIONS_BED}"

    # LOFTEE plugin code at the pinned commit.
    if [[ ! -d "${CACHE}/loftee.git" ]]; then
        log "cloning ${LOFTEE_REPO}"
        git clone --quiet --bare "${LOFTEE_REPO}" "${CACHE}/loftee.git.part"
        mv "${CACHE}/loftee.git.part" "${CACHE}/loftee.git"
    fi
    git -C "${CACHE}/loftee.git" cat-file -e "${LOFTEE_COMMIT}^{commit}"
}

build() {
    local out="$1" phylocsf="${2:-}" w="$1/tmp"
    mkdir -p "${w}"

    # 1. GERP bigWig: the cached per-region bedGraphs (Ensembl names 1, 2, ...) -> one bigWig.
    log "GERP bigWig"
    : > "${w}/chrom.sizes"
    local c
    for c in "${CHROMS[@]}"; do printf '%s\t%s\n' "${c}" "${CHROM_LEN[${c}]}" >> "${w}/chrom.sizes"; done
    local chrom start end id
    while IFS=$'\t' read -r chrom start end id _; do
        cat "${CACHE}/gerp_e113/${id}_${chrom}_${start}_${end}.bedGraph"
    done < "${REGIONS_BED}" | sort -k1,1 -k2,2n > "${w}/gerp.bedGraph"
    bedGraphToBigWig "${w}/gerp.bedGraph" "${w}/chrom.sizes" \
        "${out}/gerp_conservation_scores.homo_sapiens.GRCh38.bw"

    # 2. Ancestral FASTA: full-length contigs, N outside R1-R7, under both 22 and chr22 names.
    log "ancestral FASTA"
    local members=()
    for c in "${CHROMS[@]}"; do members+=("homo_sapiens_ancestor_GRCh38/homo_sapiens_ancestor_${c}.fa"); done
    tar -xzf "${ANC_TAR}" -C "${w}" --no-same-owner "${members[@]}"
    : > "${w}/ancestor.fa"
    for c in "${CHROMS[@]}"; do
        python3 -I "${HERE}/scripts/mask_ancestor.py" \
            "${w}/homo_sapiens_ancestor_GRCh38/homo_sapiens_ancestor_${c}.fa" \
            "${REGIONS_BED}" "${c}" "${CHROM_LEN[${c}]}" "${c},chr${c}" \
            >> "${w}/ancestor.fa" 2>> "${w}/ancestor.log"
    done
    bgzip -@ 4 -c "${w}/ancestor.fa" > "${out}/human_ancestor.fa.gz"
    samtools faidx "${out}/human_ancestor.fa.gz"

    # 3. PhyloCSF database (synthetic scores unless a real loftee.sql was given).
    log "PhyloCSF database"
    if [[ -n "${phylocsf}" ]]; then
        case "${phylocsf}" in
            *.gz) gzip -dc "${phylocsf}" > "${w}/loftee.full.sql" ;;
            *) cp "${phylocsf}" "${w}/loftee.full.sql" ;;
        esac
        python3 -I "${HERE}/scripts/make_phylocsf.py" real "${GTF}" "${REGIONS_BED}" \
            "${out}/loftee.sql" "${w}/loftee.full.sql" 2> "${w}/phylocsf.log"
    else
        python3 -I "${HERE}/scripts/make_phylocsf.py" synthetic "${GTF}" "${REGIONS_BED}" \
            "${out}/loftee.sql" 2> "${w}/phylocsf.log"
    fi

    # 4. Plugin code (git archive is deterministic for a given commit; gzip -n drops name/time).
    log "LOFTEE plugin code ${LOFTEE_COMMIT:0:7}"
    git -C "${CACHE}/loftee.git" archive --format=tar --prefix=loftee/ "${LOFTEE_COMMIT}" |
        gzip -n -9 > "${out}/${PLUGIN_TGZ}"

    # 5. Manifest: counts and content hashes (independent of compression bytes).
    log "manifest"
    bigWigToBedGraph "${out}/gerp_conservation_scores.homo_sapiens.GRCh38.bw" "${w}/gerp.check.bg"
    {
        printf 'item\tvalue\n'
        printf 'loftee_commit\t%s\n' "${LOFTEE_COMMIT}"
        printf 'gerp_bedgraph_rows\t%s\n' "$(wc -l < "${w}/gerp.check.bg")"
        printf 'gerp_bases_with_score\t%s\n' "$(awk '{s += $3 - $2} END {print s}' "${w}/gerp.check.bg")"
        printf 'gerp_content_sha256\t%s\n' "$(sha256sum < "${w}/gerp.check.bg" | cut -d' ' -f1)"
        sed 's/^chr\([^\t]*\)\t/ancestor_chr\1\t/' "${w}/ancestor.log"
        printf 'ancestor_contigs\t%s\n' "$(cut -f1 "${out}/human_ancestor.fa.gz.fai" | paste -sd, -)"
        printf 'ancestor_content_sha256\t%s\n' "$(bgzip -dc "${out}/human_ancestor.fa.gz" | sha256sum | cut -d' ' -f1)"
        printf 'phylocsf\t%s\n' "$(cut -f2- "${w}/phylocsf.log")"
        printf 'phylocsf_content_sha256\t%s\n' "$(python3 -I -c 'import sqlite3,sys,hashlib
c=sqlite3.connect(sys.argv[1]); print(hashlib.sha256("\n".join(c.iterdump()).encode()).hexdigest())' "${out}/loftee.sql")"
        printf 'plugin_tar_sha256\t%s\n' "$(gzip -dc "${out}/${PLUGIN_TGZ}" | sha256sum | cut -d' ' -f1)"
    } > "${out}/${P}.manifest.tsv"

    rm -rf "${w}"
    (cd "${out}" && find . -type f ! -name SHA256SUMS -printf '%P\n' | sort |
        xargs -d '\n' sha256sum) > "${out}/SHA256SUMS"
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
    --real-phylocsf)
        [[ -s "${2:-}" ]] || { echo "usage: $0 --real-phylocsf <loftee.sql.gz|loftee.sql>" >&2; exit 2; }
        src="$(cd "$(dirname "$2")" && pwd)/$(basename "$2")"
        ensure_inputs
        real_out="${HERE}/tmp/real-phylocsf"
        rm -rf "${real_out}"
        mkdir -p "${real_out}"
        build "${real_out}" "${src}"
        log "wrote ${real_out} with the REAL PhyloCSF slice: local use only, never publish it"
        ;;
    *) echo "usage: $0 [--verify | --real-phylocsf <loftee.sql.gz>]" >&2; exit 2 ;;
esac
