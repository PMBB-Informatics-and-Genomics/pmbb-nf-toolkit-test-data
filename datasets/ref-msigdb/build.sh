#!/usr/bin/env bash
# REF_MSIGDB: MSigDB v2026.2.Hs gene sets cut down to the sets that touch the region panel's
# genes (full membership kept), plus synthetic null sets and a synthetic BioCarta stand-in.
# BUILD_PLAN step 6; see PROVENANCE.md and the decision entry in docs/DECISIONS.md.
#
#   build.sh            build into out/ (removes any old out/ first)
#   build.sh --verify   build into a temp dir and compare against the committed SHA256SUMS
#   build.sh --out DIR  build into DIR (used by datasets/syn-postgwas-gene-lists/build.sh)
#
# Needs the nftk-test-data conda env (datasets/_common/environment.yml) on PATH.
# Inputs (downloaded once into datasets/_common/cache/msigdb/raw/, checksums pinned below):
#   - MSigDB 2026.2.Hs GMTs (CC BY 4.0 collections only; KEGG and BioCarta are never fetched)
#   - Ensembl 113 Entrez xrefs; Ensembl 113 GTF (shared panel cache, fetched if missing)
#
# Output (out/), prefix nftk_panel_msigdb:
#   .<collection>.{symbols.gmt,entrez.gmt,entrez.magma.txt} for collections
#     h.all c2.all c2.cgp c2.cp.pid c2.cp.reactome c2.cp.wikipathways c3.all c3.mir c3.tft
#     c5.go.bp c2.cp.biocarta.synthetic null
#   .genes.tsv (panel gene universe)  .sets.tsv (one row per set)  .NOTICE.txt (CC BY 4.0
#   attribution)  SHA256SUMS
set -euo pipefail
export LC_ALL=C

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
COMMON="$(cd "${HERE}/../_common" && pwd)"
CACHE="${COMMON}/cache/msigdb/raw"
REGIONS_BED="${COMMON}/regions.bed"
GTF="${COMMON}/cache/panel/Homo_sapiens.GRCh38.113.gtf.gz"
P="nftk_panel_msigdb"
MODE="${1:-build}"

MSIGDB_VERSION="2026.2.Hs"
MSIGDB_URL="https://data.broadinstitute.org/gsea-msigdb/msigdb/release/${MSIGDB_VERSION}"
ENSEMBL="https://ftp.ensembl.org/pub/release-113"
COLLECTIONS=(h.all c2.cgp c2.cp.pid c2.cp.reactome c2.cp.wikipathways c3.mir c3.tft c5.go.bp)
GTF_SHA=62f1709b40e083ce9d4cdc64a86b5ffec2c5d5371434bb7095c74dc89079c466
# sha256 of the pinned upstream files (downloaded 2026-12-02)
declare -A SHA=(
    [h.all.v2026.2.Hs.symbols.gmt]=56bba1300555fb6302844fc8cdca63406eb50fa1a2472ec86468747efb3fb89b
    [h.all.v2026.2.Hs.entrez.gmt]=a26578a72aed3171fffce4d2cda8672c41783f4deb7a3743f16b3f5af82b355e
    [c2.cgp.v2026.2.Hs.symbols.gmt]=7fe506b5a8e2fc9af88e119743b253512868978e3e1ddc09775248119bd171d1
    [c2.cgp.v2026.2.Hs.entrez.gmt]=b031e5efc1a05f3e8f54392a6c6022b6a6699cf5ea24fccaf7f745715c03c7b3
    [c2.cp.pid.v2026.2.Hs.symbols.gmt]=20a79b8b59c76a403c1158888f43255a0ef83a005b6c8db547ef90322673de9a
    [c2.cp.pid.v2026.2.Hs.entrez.gmt]=c8b1fc94f77796160d057b518eb3b4af601e8d452b6dcbaa7516091ed992f200
    [c2.cp.reactome.v2026.2.Hs.symbols.gmt]=a54f00e2016a90dfbfb33569ee45fed81633eaa2cac6da36be10ac4c3c106708
    [c2.cp.reactome.v2026.2.Hs.entrez.gmt]=b3e7c7326e2baada10c4fd9c2ba5b4e703c9a975a9159673844fc20b510a0ed4
    [c2.cp.wikipathways.v2026.2.Hs.symbols.gmt]=7d395b64048ce34be2c77897c2d2c7ebc0fefbb90bb2f1d2f62c4f822d0031c5
    [c2.cp.wikipathways.v2026.2.Hs.entrez.gmt]=a1bc4d3fea51fdb40188fa287ed416cd3d4276cad58b692eb8e00295f72f021d
    [c3.mir.v2026.2.Hs.symbols.gmt]=eaa481c2d85a95494cc5508211e6be913bf1b75fbdd7c8b817a452a677b5e1e1
    [c3.mir.v2026.2.Hs.entrez.gmt]=2cc6e0b6da5f64b16bfee5e3ac6d70565138133f3184efddb6183d320fbeaade
    [c3.tft.v2026.2.Hs.symbols.gmt]=e37adbbd41f35e2d74939478b6c3fed3d34df68073a4b09b53c4920708f6dbfb
    [c3.tft.v2026.2.Hs.entrez.gmt]=07e0eb8592de7d6aed7025f42abe5b6b561c28f0e6b24fc74bf3679e295a0d9d
    [c5.go.bp.v2026.2.Hs.symbols.gmt]=c52dedc2e3aa722406a2a0829b29e11d22deb962714a90b763a0f8cc45c17c9e
    [c5.go.bp.v2026.2.Hs.entrez.gmt]=490f05d3e2d3a0c9a9d1b80c57fddfd449878eaec356c42312240ac908f85948
    [Homo_sapiens.GRCh38.113.entrez.tsv.gz]=4ebdec7f6c97587651f08aa616b6b0be1e69681ae5ecd6a4de3aa2d1ef07350b
)

log() { printf '[ref-msigdb] %s\n' "$*" >&2; }

check_sha() {  # file expected
    local got
    got="$(sha256sum "$1" | cut -d' ' -f1)"
    [[ "${got}" == "$2" ]] || { log "checksum mismatch for $1 (got ${got}, want $2)"; return 1; }
}

fetch() {  # dest url expected_sha
    if [[ ! -s "$1" ]]; then
        log "downloading $(basename "$1")"
        mkdir -p "$(dirname "$1")"
        curl -fsS --retry 3 -o "$1.part" "$2"
        mv "$1.part" "$1"
    fi
    check_sha "$1" "$3"
}

ensure_inputs() {
    local c t f
    for c in "${COLLECTIONS[@]}"; do
        for t in symbols entrez; do
            f="${c}.v${MSIGDB_VERSION}.${t}.gmt"
            fetch "${CACHE}/${f}" "${MSIGDB_URL}/${f}" "${SHA[${f}]}"
        done
    done
    f="Homo_sapiens.GRCh38.113.entrez.tsv.gz"
    fetch "${CACHE}/${f}" "${ENSEMBL}/tsv/homo_sapiens/${f}" "${SHA[${f}]}"
    fetch "${GTF}" "${ENSEMBL}/gtf/homo_sapiens/Homo_sapiens.GRCh38.113.gtf.gz" "${GTF_SHA}"
}

build() {
    local out="$1"
    mkdir -p "${out}"
    python3 -I "${HERE}/scripts/select_sets.py" "${REGIONS_BED}" "${GTF}" \
        "${CACHE}/Homo_sapiens.GRCh38.113.entrez.tsv.gz" "${CACHE}" "${MSIGDB_VERSION}" "${out}" "${P}"
    # no restricted-licence content may leave this script
    if cut -f1 "${out}"/*.gmt | grep -E '^(KEGG_|ST_)|^BIOCARTA_' | grep -v '^BIOCARTA_NFTK_SYNTH_' | grep -q .; then
        log "restricted gene set (KEGG/BioCarta/STKE) in output"; exit 1
    fi
    # CC BY 4.0 attribution travels with the release assets
    cat > "${out}/${P}.NOTICE.txt" <<EOF
${P}: a subset of the Molecular Signatures Database (MSigDB) v${MSIGDB_VERSION}
(${MSIGDB_URL}/), cut down to gene sets that touch the pmbb-nf-toolkit region panel,
for pipeline tests. Gene sets named NFTK_NULL_* and BIOCARTA_NFTK_SYNTH_* are synthetic
and contain no MSigDB, KEGG or BioCarta content.

MSigDB is copyright (c) 2004-2025 Broad Institute, Inc., Massachusetts Institute of
Technology, and Regents of the University of California, and is distributed under the
Creative Commons Attribution 4.0 International License
(https://creativecommons.org/licenses/by/4.0/). Licence terms:
https://www.gsea-msigdb.org/gsea/msigdb_license_terms.jsp
Changes: gene sets selected (see ${P}.sets.tsv); set contents unchanged; MAGMA set-annot
format added. KEGG and BioCarta derived sets were not used.

Cite: Subramanian et al. 2005, PNAS 102:15545-15550; Liberzon et al. 2011,
Bioinformatics 27:1739-1740; Liberzon et al. 2015, Cell Systems 1:417-425.
EOF
    (cd "${out}" && find . -type f ! -name SHA256SUMS -printf '%P\n' | sort | xargs -d '\n' sha256sum) > "${out}/SHA256SUMS"
}

case "${MODE}" in
    build)
        ensure_inputs
        rm -rf "${HERE}/out"
        build "${HERE}/out"
        log "done: $(tail -n +2 "${HERE}/out/${P}.sets.tsv" | wc -l) sets, $(du -sh "${HERE}/out" | cut -f1)"
        ;;
    --out)
        [[ $# -eq 2 ]] || { echo "usage: $0 --out DIR" >&2; exit 2; }
        ensure_inputs
        build "$2"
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
    *) echo "usage: $0 [--verify | --out DIR]" >&2; exit 2 ;;
esac
