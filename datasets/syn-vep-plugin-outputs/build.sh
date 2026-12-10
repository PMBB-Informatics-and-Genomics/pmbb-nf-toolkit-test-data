#!/usr/bin/env bash
# SYN_VEP_PLUGIN_OUTPUTS: synthetic stand-ins for the licensed VEP plugin data (CADD v1.7, dbNSFP
# 4.9a, SpliceAI v1.3) with the real file names and layouts and FABRICATED, seeded scores, for
# exactly the syn-vep-input-v1 variants (every SNV position with all three ALTs, every indel).
# bgzipped + tabix-indexed so the real VEP 113 plugins read them. See PROVENANCE.md, NOTICE.txt
# and docs/DECISIONS.md.
#
#   build.sh            build into out/ (removes any old out/ first)
#   build.sh --verify   build into a temp dir and compare against the committed SHA256SUMS
#   build.sh --check    run VEP 113 (docker) with the CADD, dbNSFP and SpliceAI plugins on the
#                       syn-vep-input VCFs and write vep_check.md (needs docker and out/)
#
# Needs the nftk-test-data conda env (datasets/_common/environment.yml) on PATH.
# Inputs:
#   - syn-vep-input variants.tsv (release syn-vep-input-v1, or the local out/ if it matches
#     that dataset's committed SHA256SUMS)
#   - ref_grch38_panel.fa.gz (+ .fai/.gzi) from ref-grch38-fasta-v1 (same rule), for bcftools csq
#   - Ensembl 113 GFF3 for chromosomes 1, 2, 10, 19, 22 (sha256-pinned), cached in
#     datasets/_common/cache/syn-vep-plugin-outputs/raw/ (reused from the syn-saige-group-files
#     cache when it is there)
#
# Output (out/):
#   whole_genome_SNVs.tsv.gz, gnomad.genomes.r4.0.indel.tsv.gz (+ .tbi)   CADD layout
#   dbNSFP4.9a_grch38.gz (+ .tbi), dbNSFP4.9a.readme.txt                    dbNSFP 4.x layout
#   spliceai_scores.raw.snv.hg38.vcf.gz, spliceai_scores.raw.indel.hg38.vcf.gz (+ .tbi)
#   truth.tsv     per syn-vep-input record: consequence class and the fabricated scores
#   NOTICE.txt    the scores are fabricated
#   SHA256SUMS
set -euo pipefail
export LC_ALL=C

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
COMMON="$(cd "${HERE}/../_common" && pwd)"
DATASETS="$(cd "${HERE}/.." && pwd)"
CACHE="${COMMON}/cache/syn-vep-plugin-outputs"
ALT_RAW="${COMMON}/cache/saige-group-files/raw"   # same pinned GFF3 files, if already downloaded
GH_REPO="PMBB-Informatics-and-Genomics/pmbb-nf-toolkit-test-data"
MODE="${1:-build}"

SEED="nftk-syn-vep-plugin-outputs-v1"
CHROMS=(1 2 10 19 22)
ENSEMBL="https://ftp.ensembl.org/pub/release-113"
# sha256 of the Ensembl 113 GFF3 files (same pins as syn-saige-group-files)
declare -A SHA=(
    [Homo_sapiens.GRCh38.113.chromosome.1.gff3.gz]=2f07186a1fbe88ad1c1822443962d011d4921d4778858ae6ca0cf96b8f3ea530
    [Homo_sapiens.GRCh38.113.chromosome.2.gff3.gz]=40d84bf55a0e9fe1649e7d1167d3381a3ab560c7fb21ea06a390b64bf16d3bc5
    [Homo_sapiens.GRCh38.113.chromosome.10.gff3.gz]=0aeeae1c3038eefa88165a11104f2b6523457b6f4c1fadaea2b69d65f98d356a
    [Homo_sapiens.GRCh38.113.chromosome.19.gff3.gz]=25035227b5f0fb294138168b780ecd03ac8be9ee8b616442013d7857c90aaec2
    [Homo_sapiens.GRCh38.113.chromosome.22.gff3.gz]=20b5eff9aa90c936d5cc9c6fa514c6a9678cfebe0aa3b3882b84337284ecc102
)
# --check: VEP image (its bundled /plugins = VEP_plugins for release 113) and the dbNSFP
# columns the legacy VEP pipeline requests (vep_plugins.yaml)
VEP_IMAGE="ensemblorg/ensembl-vep:release_113.4@sha256:d46fbc66e5ee1c90184d0ea7c692c76984bd9a0c7607ae83d5f3cbdfcc95767a"
DBNSFP_FIELDS="Ensembl_transcriptid,Uniprot_acc,VEP_canonical,LRT_pred,SIFT_pred,MutationTaster_pred,Polyphen2_HDIV_pred,Polyphen2_HVAR_pred,REVEL_score"

log() { printf '[syn-vep-plugin-outputs] %s\n' "$*" >&2; }

check_sha() {  # file expected
    local got
    got="$(sha256sum "$1" | cut -d' ' -f1)"
    [[ "${got}" == "$2" ]] || { log "checksum mismatch for $1 (got ${got}, want $2)"; return 1; }
}

# release_file <dataset dir name> <tag> <file> <dest dir>: echo the path of a file of another
# dataset, using its local out/ copy if it matches that dataset's committed SHA256SUMS, else
# downloading it from the release.
release_file() {
    local ds="$1" tag="$2" f="$3" dest="$4" want
    want="$(awk -v f="${f}" '$2==f {print $1}' "${DATASETS}/${ds}/SHA256SUMS")"
    [[ -n "${want}" ]] || { log "no ${f} line in ${ds}/SHA256SUMS"; exit 1; }
    if [[ -s "${DATASETS}/${ds}/out/${f}" ]] && check_sha "${DATASETS}/${ds}/out/${f}" "${want}" 2>/dev/null; then
        printf '%s\n' "${DATASETS}/${ds}/out/${f}"
        return
    fi
    mkdir -p "${dest}"
    if [[ ! -s "${dest}/${f}" ]]; then
        log "downloading ${f} from release ${tag}"
        gh release download "${tag}" --repo "${GH_REPO}" -p "${f}" -D "${dest}" --clobber
    fi
    check_sha "${dest}/${f}" "${want}"
    printf '%s\n' "${dest}/${f}"
}

ensure_inputs() {
    local c n f
    mkdir -p "${CACHE}/raw"
    for c in "${CHROMS[@]}"; do
        n="Homo_sapiens.GRCh38.113.chromosome.${c}.gff3.gz"
        f="${CACHE}/raw/${n}"
        if [[ ! -s "${f}" && -s "${ALT_RAW}/${n}" ]]; then cp "${ALT_RAW}/${n}" "${f}"; fi
        if [[ ! -s "${f}" ]]; then
            log "downloading ${n}"
            curl -fsS --retry 3 -o "${f}.part" "${ENSEMBL}/gff3/homo_sapiens/${n}"
            mv "${f}.part" "${f}"
        fi
        check_sha "${f}" "${SHA[${n}]}"
    done
    VARIANTS="$(release_file syn-vep-input syn-vep-input-v1 variants.tsv "${CACHE}/releases")"
    FASTA="$(release_file ref-grch38-fasta ref-grch38-fasta-v1 ref_grch38_panel.fa.gz "${CACHE}/releases")"
    release_file ref-grch38-fasta ref-grch38-fasta-v1 ref_grch38_panel.fa.gz.fai "${CACHE}/releases" > /dev/null
    release_file ref-grch38-fasta ref-grch38-fasta-v1 ref_grch38_panel.fa.gz.gzi "${CACHE}/releases" > /dev/null
}

build() {
    local out="$1" w="$1/tmp" c f
    mkdir -p "${w}"

    # -- chr-prefixed Ensembl 113 GFF3 (all features) of the five chromosomes --------------------
    { printf '##gff-version 3\n'
      for c in "${CHROMS[@]}"; do
          gzip -dc "${CACHE}/raw/Homo_sapiens.GRCh38.113.chromosome.${c}.gff3.gz" \
              | awk -F'\t' -v OFS='\t' '/^#/ {next} {$1 = "chr" $1; print}'
      done
    } > "${w}/genes.gff3"

    # -- alleles to score: each SNV position x its three ALTs, and each indel -------------------
    { printf '##fileformat=VCFv4.2\n'
      for c in "${CHROMS[@]}"; do printf '##contig=<ID=chr%s>\n' "${c}"; done
      printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'
      tail -n +2 "${VARIANTS}" | awk -F'\t' -v OFS='\t' '
          $9 == "snv" { k = $2 SUBSEP $3; if (!(k in seen)) { seen[k] = 1
              for (i = 1; i <= 4; i++) { b = substr("ACGT", i, 1); if (b != $4) print $2, $3, ".", $4, b, ".", ".", "." } } }
          $9 == "indel" { print $2, $3, ".", $4, $5, ".", ".", "." }'
    } | bcftools sort -T "${w}" -Ou 2>/dev/null > "${w}/alleles.bcf"

    # -- consequences per allele and transcript (bcftools csq, local, all transcripts) ----------
    bcftools csq --no-version -l -f "${FASTA}" -g "${w}/genes.gff3" -Ou "${w}/alleles.bcf" 2>"${w}/csq.log" \
        | bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%BCSQ\n' > "${w}/csq.tsv"
    [[ -s "${w}/csq.tsv" ]] || { log "csq produced nothing"; cat "${w}/csq.log" >&2; exit 1; }

    # -- fabricated plugin tables ---------------------------------------------------------------
    python3 -I "${HERE}/scripts/make_plugin_files.py" "${VARIANTS}" "${w}/csq.tsv" "${w}/genes.gff3" "${SEED}" "${w}"

    for f in whole_genome_SNVs.tsv gnomad.genomes.r4.0.indel.tsv; do
        bgzip -c "${w}/${f}" > "${out}/${f}.gz"
        tabix -s 1 -b 2 -e 2 "${out}/${f}.gz"
    done
    bgzip -c "${w}/dbNSFP4.9a_grch38" > "${out}/dbNSFP4.9a_grch38.gz"
    tabix -s 1 -b 2 -e 2 "${out}/dbNSFP4.9a_grch38.gz"
    for f in spliceai_scores.raw.snv.hg38.vcf spliceai_scores.raw.indel.hg38.vcf; do
        bgzip -c "${w}/${f}" > "${out}/${f}.gz"
        tabix -p vcf "${out}/${f}.gz"
    done
    cp "${w}/truth.tsv" "${w}/dbNSFP4.9a.readme.txt" "${out}/"
    cp "${HERE}/NOTICE.txt" "${out}/NOTICE.txt"

    # -- checks: CADD covers every record; SNV positions have all three ALTs ---------------------
    local n_snv_pos n_cadd_snv n_indel n_cadd_indel
    n_snv_pos="$(tail -n +2 "${VARIANTS}" | awk -F'\t' '$9 == "snv" {print $2, $3}' | sort -u | wc -l)"
    n_cadd_snv="$(zcat "${out}/whole_genome_SNVs.tsv.gz" | grep -vc '^#')"
    [[ "${n_cadd_snv}" -eq $((3 * n_snv_pos)) ]] || { log "CADD SNV rows ${n_cadd_snv} != 3 x ${n_snv_pos}"; exit 1; }
    n_indel="$(tail -n +2 "${VARIANTS}" | awk -F'\t' '$9 == "indel"' | wc -l)"
    n_cadd_indel="$(zcat "${out}/gnomad.genomes.r4.0.indel.tsv.gz" | grep -vc '^#')"
    [[ "${n_cadd_indel}" -eq "${n_indel}" ]] || { log "CADD indel rows ${n_cadd_indel} != ${n_indel}"; exit 1; }
    [[ "$(($(wc -l < "${out}/truth.tsv") - 1))" -eq "$(($(wc -l < "${VARIANTS}") - 1))" ]] \
        || { log "truth.tsv does not cover every record"; exit 1; }

    rm -rf "${w}"
    (cd "${out}" && find . -type f ! -name SHA256SUMS -printf '%P\n' | sort | xargs -d '\n' sha256sum) > "${out}/SHA256SUMS"
}

check() {
    [[ -s "${HERE}/out/SHA256SUMS" ]] || { log "build first"; exit 1; }
    command -v docker >/dev/null || { log "--check needs docker"; exit 1; }
    CHECK_TMP="$(mktemp -d)"; trap 'rm -rf "${CHECK_TMP}"' EXIT
    local w="${CHECK_TMP}" tgz f c
    mkdir -p "${w}/cache" "${w}/io" "${w}/ref" "${w}/plugin_data"
    tgz="$(release_file ref-vep-cache ref-vep-cache-v1 ref_vep_cache_113_GRCh38_panel.tar.gz "${CACHE}/releases")"
    tar -xzf "${tgz}" -C "${w}/cache"
    for f in ref_grch38_panel.fa.gz ref_grch38_panel.fa.gz.fai ref_grch38_panel.fa.gz.gzi; do
        cp "$(release_file ref-grch38-fasta ref-grch38-fasta-v1 "${f}" "${CACHE}/releases")" "${w}/ref/"
    done
    # the syn-vep-input VCFs, concatenated
    for c in "${CHROMS[@]}"; do
        cp "$(release_file syn-vep-input syn-vep-input-v1 "chromosome_${c}.info.vcf.gz" "${CACHE}/releases")" "${w}/io/"
    done
    local vcfs=()
    for c in "${CHROMS[@]}"; do vcfs+=("${w}/io/chromosome_${c}.info.vcf.gz"); done
    bcftools concat --no-version -Ov -o "${w}/io/input.vcf" "${vcfs[@]}"
    cp "${HERE}"/out/*.gz "${HERE}"/out/*.tbi "${HERE}/out/dbNSFP4.9a.readme.txt" "${w}/plugin_data/"
    chmod -R a+rwX "${w}"
    docker run --rm --network none -u "$(id -u):$(id -g)" \
        -v "${w}/cache:/cache:ro" -v "${w}/io:/io" -v "${w}/ref:/ref:ro" -v "${w}/plugin_data:/pd:ro" "${VEP_IMAGE}" \
        vep --offline --cache --dir_cache /cache --species homo_sapiens --assembly GRCh38 \
            --cache_version 113 --everything --fork 4 --no_stats --fasta /ref/ref_grch38_panel.fa.gz \
            --dir_plugins /plugins \
            --plugin CADD,snv=/pd/whole_genome_SNVs.tsv.gz,indels=/pd/gnomad.genomes.r4.0.indel.tsv.gz \
            --plugin "dbNSFP,/pd/dbNSFP4.9a_grch38.gz,${DBNSFP_FIELDS}" \
            --plugin SpliceAI,snv=/pd/spliceai_scores.raw.snv.hg38.vcf.gz,indel=/pd/spliceai_scores.raw.indel.hg38.vcf.gz \
            -i /io/input.vcf --tab -o /io/vep.tsv --warning_file /io/vep_warnings.txt
    # plugin source checksums, to record which plugin code ran
    docker run --rm "${VEP_IMAGE}" sha256sum /plugins/CADD.pm /plugins/dbNSFP.pm /plugins/SpliceAI.pm > "${w}/plugins.sha256"
    python3 -I "${HERE}/scripts/plugin_check.py" "${w}/io/vep.tsv" "${HERE}/out/truth.tsv" \
        "${w}/io/vep_warnings.txt" "${w}/plugins.sha256" "${VEP_IMAGE}" "${DBNSFP_FIELDS}" > "${HERE}/vep_check.md"
    log "plugin check passed; report in vep_check.md"
}

case "${MODE}" in
    build)
        ensure_inputs
        rm -rf "${HERE}/out"
        mkdir -p "${HERE}/out"
        build "${HERE}/out"
        log "done: $(du -sh "${HERE}/out" | cut -f1)"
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
    --check) check ;;
    *) echo "usage: $0 [--verify|--check]" >&2; exit 2 ;;
esac
