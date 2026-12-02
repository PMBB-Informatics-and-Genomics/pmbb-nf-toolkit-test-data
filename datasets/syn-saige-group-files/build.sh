#!/usr/bin/env bash
# SYN_SAIGE_GROUP_FILES: SAIGE gene-based group files over the panel genes, with variant IDs
# that match the core genotype fixture (release core-1kg-hg38-panel-geno-v1).
# BUILD_PLAN step 6; see PROVENANCE.md and the decision entry in docs/DECISIONS.md.
#
#   build.sh            build into out/ (removes any old out/ first)
#   build.sh --verify   build into a temp dir and compare against the committed SHA256SUMS
#
# Needs the nftk-test-data conda env (datasets/_common/environment.yml) on PATH.
# Inputs (downloaded once into datasets/_common/cache/saige-group-files/, checksums pinned below):
#   - Ensembl 113 GFF3 + DNA FASTA for chromosomes 1, 2, 10, 19, 22
#   - core_1kg_hg38_panel.pvar from release core-1kg-hg38-panel-geno-v1 (or the local build of
#     datasets/core-1kg-hg38-panel-geno/out/, if its checksum matches that release)
#
# Output (out/), prefix syn_saige_group:
#   .chr{1,2,10,19,22}.txt  SAIGE group files (group_file_prefix = .../syn_saige_group.chr with
#                           chromosome_list ["1","2","10","19","22"])
#   .genes.tsv .variants.tsv .gene_list.txt  SHA256SUMS
set -euo pipefail
export LC_ALL=C

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
COMMON="$(cd "${HERE}/../_common" && pwd)"
CACHE="${COMMON}/cache/saige-group-files"
REGIONS_BED="${COMMON}/regions.bed"
CORE_DIR="$(cd "${HERE}/../core-1kg-hg38-panel-geno" && pwd)"
CORE_TAG="core-1kg-hg38-panel-geno-v1"
CORE_PVAR="core_1kg_hg38_panel.pvar"
GH_REPO="PMBB-Informatics-and-Genomics/pmbb-nf-toolkit-test-data"
P="syn_saige_group"
MODE="${1:-build}"

ENSEMBL="https://ftp.ensembl.org/pub/release-113"
CHROMS=(1 2 10 19 22)
# Genes listed in .gene_list.txt (the gene PheWAS gene_list_file): one anchor gene per region.
GENE_LIST="PCSK9,APOB,TCF7L2,LDLR,APOE,APOL1,PNPLA3"
# sha256 of the pinned upstream files (Ensembl 113, downloaded 2026-12-02)
declare -A SHA=(
    [Homo_sapiens.GRCh38.113.chromosome.1.gff3.gz]=2f07186a1fbe88ad1c1822443962d011d4921d4778858ae6ca0cf96b8f3ea530
    [Homo_sapiens.GRCh38.113.chromosome.2.gff3.gz]=40d84bf55a0e9fe1649e7d1167d3381a3ab560c7fb21ea06a390b64bf16d3bc5
    [Homo_sapiens.GRCh38.113.chromosome.10.gff3.gz]=0aeeae1c3038eefa88165a11104f2b6523457b6f4c1fadaea2b69d65f98d356a
    [Homo_sapiens.GRCh38.113.chromosome.19.gff3.gz]=25035227b5f0fb294138168b780ecd03ac8be9ee8b616442013d7857c90aaec2
    [Homo_sapiens.GRCh38.113.chromosome.22.gff3.gz]=20b5eff9aa90c936d5cc9c6fa514c6a9678cfebe0aa3b3882b84337284ecc102
    [Homo_sapiens.GRCh38.dna.chromosome.1.fa.gz]=05d4d42ed292962055afb9774a1a29a691d7b285fd85dbf9069c050a273e0d3c
    [Homo_sapiens.GRCh38.dna.chromosome.2.fa.gz]=c101aee8b217f7032d97b45b10c9a6472287375c629c0917f43d764166b774fa
    [Homo_sapiens.GRCh38.dna.chromosome.10.fa.gz]=17a19a82c2777d41fba56fe0dfe3190995d0c8c24384d349ac44d9a21a70a510
    [Homo_sapiens.GRCh38.dna.chromosome.19.fa.gz]=c6314bbffba1f32c35d8e7a4b4f1646cf1654982bec3f349db88d9e59c54933f
    [Homo_sapiens.GRCh38.dna.chromosome.22.fa.gz]=974f97ac8ef7ffae971b63b47608feda327403be40c27e391ee4a1a78b800df5
)

log() { printf '[syn-saige-group-files] %s\n' "$*" >&2; }

check_sha() {  # file expected
    local got
    got="$(sha256sum "$1" | cut -d' ' -f1)"
    [[ "${got}" == "$2" ]] || { log "checksum mismatch for $1 (got ${got}, want $2)"; return 1; }
}

fetch() {  # name url
    local f="${CACHE}/raw/$1"
    if [[ ! -s "${f}" ]]; then
        log "downloading $1"
        mkdir -p "${CACHE}/raw"
        curl -fsS --retry 3 -o "${f}.part" "$2"
        mv "${f}.part" "${f}"
    fi
    check_sha "${f}" "${SHA[$1]}"
}

ensure_inputs() {
    local c
    for c in "${CHROMS[@]}"; do
        fetch "Homo_sapiens.GRCh38.113.chromosome.${c}.gff3.gz" "${ENSEMBL}/gff3/homo_sapiens/Homo_sapiens.GRCh38.113.chromosome.${c}.gff3.gz"
        fetch "Homo_sapiens.GRCh38.dna.chromosome.${c}.fa.gz" "${ENSEMBL}/fasta/homo_sapiens/dna/Homo_sapiens.GRCh38.dna.chromosome.${c}.fa.gz"
    done
    # chr-prefixed, bgzipped FASTA of the five chromosomes, for bcftools csq
    local fa="${CACHE}/panel_chroms.fa.gz"
    if [[ ! -s "${fa}.fai" ]]; then
        log "making chr-prefixed FASTA (5 chromosomes)"
        for c in "${CHROMS[@]}"; do
            gzip -dc "${CACHE}/raw/Homo_sapiens.GRCh38.dna.chromosome.${c}.fa.gz" | sed "1s/^>.*/>chr${c}/"
        done | bgzip -@4 > "${fa}.part"
        mv "${fa}.part" "${fa}"
        samtools faidx "${fa}"
    fi
    # core genotype variant list (pinned to the published release by its SHA256SUMS line)
    local want
    want="$(awk -v f="${CORE_PVAR}" '$2==f {print $1}' "${CORE_DIR}/SHA256SUMS")"
    [[ -n "${want}" ]] || { log "no ${CORE_PVAR} line in ${CORE_DIR}/SHA256SUMS"; exit 1; }
    if [[ -s "${CORE_DIR}/out/${CORE_PVAR}" ]] && check_sha "${CORE_DIR}/out/${CORE_PVAR}" "${want}" 2>/dev/null; then
        PVAR="${CORE_DIR}/out/${CORE_PVAR}"
    else
        PVAR="${CACHE}/core/${CORE_PVAR}"
        if [[ ! -s "${PVAR}" ]]; then
            log "downloading ${CORE_PVAR} from release ${CORE_TAG}"
            mkdir -p "${CACHE}/core"
            gh release download "${CORE_TAG}" --repo "${GH_REPO}" -p "${CORE_PVAR}" -D "${CACHE}/core" --clobber
        fi
        check_sha "${PVAR}" "${want}"
    fi
}

build() {
    local out="$1" w="$1/tmp" c
    mkdir -p "${w}"

    # -- canonical protein-coding transcripts of genes overlapping R1-R7 (Ensembl 113) ----
    : > "${w}/genes.tsv"
    { printf '##gff-version 3\n'
      for c in "${CHROMS[@]}"; do
          gzip -dc "${CACHE}/raw/Homo_sapiens.GRCh38.113.chromosome.${c}.gff3.gz" \
              | python3 -I "${HERE}/scripts/canonical_gff.py" "${REGIONS_BED}" "${w}/c${c}.gff3" "${w}/c${c}.genes.tsv"
          grep -v '^#' "${w}/c${c}.gff3"
          cat "${w}/c${c}.genes.tsv" >> "${w}/genes.tsv"
      done
    } > "${w}/canonical.gff3"

    # -- core genotype variants inside R1-R7, as a sites-only VCF -------------------------
    awk -F'\t' '{print $1"\t"$2+1"\t"$3}' "${REGIONS_BED}" > "${w}/regions.txt"
    { printf '##fileformat=VCFv4.2\n'
      grep '^##contig' "${PVAR}"
      printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'
      grep -v '^#' "${PVAR}" | awk -F'\t' -v OFS='\t' '{print $1,$2,$3,$4,$5,".",".","."}'
    } | bgzip > "${w}/sites.vcf.gz"
    tabix -p vcf "${w}/sites.vcf.gz"

    # -- consequences: bcftools csq, per variant (-l), canonical transcripts only ----------
    bcftools view --no-version -R "${w}/regions.txt" --regions-overlap pos -Ou "${w}/sites.vcf.gz" \
        | bcftools csq --no-version -l -f "${CACHE}/panel_chroms.fa.gz" -g "${w}/canonical.gff3" -Ou 2>"${w}/csq.log" \
        | bcftools query -f '%CHROM\t%POS\t%ID\t%BCSQ\n' > "${w}/csq.tsv"
    [[ -s "${w}/csq.tsv" ]] || { log "csq produced nothing"; cat "${w}/csq.log" >&2; exit 1; }

    # -- group files -------------------------------------------------------------------
    python3 -I "${HERE}/scripts/make_groups.py" "${w}/genes.tsv" "${w}/csq.tsv" "${out}" "${P}" "${GENE_LIST}"

    # every group-file variant must be a core genotype ID inside regions.bed
    grep -v '^#' "${PVAR}" | cut -f3 | sort > "${w}/core_ids.txt"
    tail -n +2 "${out}/${P}.variants.tsv" | cut -f1 | sort -u > "${w}/group_ids.txt"
    [[ -z "$(comm -23 "${w}/group_ids.txt" "${w}/core_ids.txt")" ]] || { log "group variant not in core genotypes"; exit 1; }

    rm -rf "${w}"
    (cd "${out}" && find . -type f ! -name SHA256SUMS -printf '%P\n' | sort | xargs -d '\n' sha256sum) > "${out}/SHA256SUMS"
}

case "${MODE}" in
    build)
        ensure_inputs
        rm -rf "${HERE}/out"
        mkdir -p "${HERE}/out"
        build "${HERE}/out"
        log "done: $(tail -n +2 "${HERE}/out/${P}.genes.tsv" | wc -l) genes, $(tail -n +2 "${HERE}/out/${P}.variants.tsv" | wc -l) gene-variant rows"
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
    *) echo "usage: $0 [--verify]" >&2; exit 2 ;;
esac
