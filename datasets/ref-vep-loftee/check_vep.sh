#!/usr/bin/env bash
# Check that the built ref-vep-loftee files work with VEP 113 + LOFTEE (grch38 branch) on panel
# variants, offline, and write vep_check.md. Not part of the build; needs docker.
#
#   check_vep.sh [--cache <ref_vep_cache_113_GRCh38_panel.tar.gz>]
#
# Annotation source: the panel VEP cache tarball (release ref-vep-cache-v1) if --cache is given,
# else Ensembl 113 GTF transcripts (--gtf; same transcript models as the cache).
# Inputs (read-only): this dataset's out/, the core genotype VCF
# (core-1kg-hg38-panel-geno out/ or its release), the panel GRCh38 FASTA (ref-grch38-fasta out/
# or its release), the Ensembl 113 GTF in datasets/_common/cache/.
#
# The official VEP image has no samtools, which LOFTEE calls for the ancestral-allele check
# (`samtools faidx`); without it that check is silently skipped. The script mounts the conda env's
# samtools into the container so the check really runs.
set -euo pipefail
export LC_ALL=C

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
DATASETS="$(cd "${HERE}/.." && pwd)"
COMMON="${DATASETS}/_common"
IMAGE="ensemblorg/ensembl-vep:release_113.4@sha256:d46fbc66e5ee1c90184d0ea7c692c76984bd9a0c7607ae83d5f3cbdfcc95767a"
GENO_VCF="${DATASETS}/core-1kg-hg38-panel-geno/out/core_1kg_hg38_panel.vcf.gz"
FASTA="${DATASETS}/ref-grch38-fasta/out/ref_grch38_panel.fa.gz"
GTF="${COMMON}/cache/panel/Homo_sapiens.GRCh38.113.gtf.gz"
[[ -s "${GTF}" ]] || GTF="${COMMON}/cache/loftee/Homo_sapiens.GRCh38.113.gtf.gz"
CACHE_TGZ=""
if [[ "${1:-}" == "--cache" ]]; then CACHE_TGZ="$(cd "$(dirname "$2")" && pwd)/$(basename "$2")"; fi

log() { printf '[ref-vep-loftee check] %s\n' "$*" >&2; }
for f in "${HERE}/out/loftee.sql" "${GENO_VCF}" "${FASTA}" "${GTF}"; do
    [[ -s "${f}" ]] || { log "missing input ${f}"; exit 1; }
done

w="${HERE}/tmp/vep_check"
rm -rf "${w}"
mkdir -p "${w}/data" "${w}/bin" "${w}/vep"
chmod 777 "${w}/vep"

# Test variants: core-fixture variants within 10 bp of an Ensembl 113 protein-coding CDS in R1-R7.
gzip -dc "${GTF}" | awk -F'\t' 'BEGIN{OFS="\t"} $3=="CDS" && $9 ~ /transcript_biotype "protein_coding"/ {
    s = $4 - 11; if (s < 0) s = 0; print "chr" $1, s, $5 + 10 }' |
    sort -k1,1 -k2,2n | bedtools merge > "${w}/cds10.bed"
bedtools intersect -a "${w}/cds10.bed" -b "${COMMON}/regions.bed" > "${w}/cds10.panel.bed"
bcftools view --no-version -G -R "${w}/cds10.panel.bed" "${GENO_VCF}" -Ou |
    bcftools sort -Oz -o "${w}/data/test.vcf.gz"
n_in="$(bcftools view -H "${w}/data/test.vcf.gz" | wc -l)"
log "${n_in} test variants"

# LOFTEE code + data from out/.
tar -xzf "${HERE}"/out/loftee-grch38-*.tar.gz -C "${w}"
cp "${HERE}"/out/gerp_conservation_scores.homo_sapiens.GRCh38.bw "${HERE}"/out/human_ancestor.fa.gz* \
    "${HERE}/out/loftee.sql" "${w}/data/"
cp "${FASTA}" "${FASTA}.fai" "${FASTA}.gzi" "${w}/data/"
fa_name="$(basename "${FASTA}")"

src_args=()
if [[ -n "${CACHE_TGZ}" ]]; then
    mkdir -p "${w}/cache"
    tar -xzf "${CACHE_TGZ}" -C "${w}/cache"
    src_args=(--offline --cache --dir_cache /work/cache --cache_version 113 --assembly GRCh38)
    source_desc="panel VEP cache ($(basename "${CACHE_TGZ}"))"
else
    gzip -dc "${GTF}" | awk -F'\t' '$1 ~ /^(1|2|10|19|22)$/' | sort -k1,1 -k4,4n -k5,5n -t$'\t' |
        bgzip -c > "${w}/data/genes.gtf.gz"
    tabix -p gff "${w}/data/genes.gtf.gz"
    src_args=(--offline --gtf /work/data/genes.gtf.gz --assembly GRCh38)
    source_desc="Ensembl 113 GTF (--gtf)"
fi

# samtools for LOFTEE's ancestral check (conda build; libs found via its RPATH).
env_prefix="$(dirname "$(dirname "$(command -v samtools)")")"
printf '#!/bin/sh\nexec /opt/nftk/bin/samtools "$@"\n' > "${w}/bin/samtools"
chmod +x "${w}/bin/samtools"

run_vep() {  # run_vep <output name> [extra plugin options]
    docker run --rm --network none -u "$(id -u):$(id -g)" \
        -v "${w}:/work" -v "${env_prefix}:/opt/nftk:ro" \
        -e PATH="/work/bin:/opt/vep/src/ensembl-vep:/usr/local/sbin:/usr/local/bin:/usr/sbin:/usr/bin:/sbin:/bin" \
        -e PERL5LIB="/work/loftee:/opt/vep/src/ensembl-vep:/opt/vep/src/ensembl-vep/modules" \
        "${IMAGE}" vep --input_file /work/data/test.vcf.gz --format vcf \
        "${src_args[@]}" --fasta "/work/data/${fa_name}" \
        --dir_plugins /work/loftee \
        --plugin "LoF,loftee_path:/work/loftee,human_ancestor_fa:/work/data/human_ancestor.fa.gz,conservation_file:/work/data/loftee.sql,gerp_bigwig:/work/data/gerp_conservation_scores.homo_sapiens.GRCh38.bw" \
        --plugin "ancestral,human_ancestor_fa:/work/data/human_ancestor.fa.gz" \
        --tab --no_stats --force_overwrite --fork 4 --buffer_size 2000 \
        --fields "Uploaded_variation,Location,Allele,Gene,Feature,BIOTYPE,Consequence,LoF,LoF_filter,LoF_flags,LoF_info,ancestral" \
        --output_file "/work/vep/$1" "${@:2}"
}

log "VEP 113 + LOFTEE (${source_desc})"
run_vep loftee.tsv

python3 -I "${HERE}/scripts/summarise_vep.py" "${w}/vep/loftee.tsv" "${n_in}" "${source_desc}" \
    "${IMAGE}" \
    "$(cut -f2 "${HERE}/manifest.tsv" | sed -n 2p)" > "${HERE}/vep_check.md"
cat "${HERE}/vep_check.md"
