# REF_VEP_SPLICEAI: SpliceAI precomputed scores for the VEP SpliceAI plugin (instructions only)

**Storage: instructions only.** No SpliceAI data is in this repo or its releases, and none may be
added. Download steps: `DOWNLOAD.md`. CI stand-in: `SYN_VEP_PLUGIN_OUTPUTS` (synthetic VCF with
the SpliceAI INFO header, in the VEP pipeline repo; follow-up). BUILD_PLAN step 10.

## Source

| Item | Value (checked 2026-12-02) |
|---|---|
| Provider | Illumina, SpliceAI v1.3 (Jaganathan et al., Cell 2019, <https://doi.org/10.1016/j.cell.2018.12.015>); code <https://github.com/Illumina/SpliceAI> |
| Download | Illumina BaseSpace project <https://basespace.illumina.com/s/otSPW8hnhaZR> (linked from the README and from the VEP plugin docs); needs an Illumina account |
| Files used by the pipelines | `spliceai_scores.raw.snv.hg38.vcf.gz`, `spliceai_scores.raw.indel.hg38.vcf.gz` (all possible substitutions, 1-base insertions and 1-4-base deletions within genes; "raw" = unmasked) |
| Licence | Precomputed annotations: "free for academic and not-for-profit use; other use requires a commercial license from Illumina, Inc." (README). Models: CC BY-NC 4.0. Code: PolyForm Strict 1.0.0. No redistribution right is granted. |
| Format | VCF, `INFO/SpliceAI=ALLELE|SYMBOL|DS_AG|DS_AL|DS_DG|DS_DL|DP_AG|DP_AL|DP_DG|DP_DL`, GRCh38; `build.sh` detects and keeps the file's chromosome naming |
| VEP plugin | `SpliceAI.pm`, VEP_plugins `release/113` (<https://github.com/Ensembl/VEP_plugins/blob/release/113/SpliceAI.pm>): `--plugin SpliceAI,snv=<snv.vcf.gz>,indel=<indel.vcf.gz>[,cutoff=0.5]`, files indexed with `tabix -p vcf` |

## Why we don't redistribute it

- **Licence.** Free for academic and not-for-profit use only, with no right to redistribute;
  publishing even a panel slice in a public repo would hand it to commercial users too.
- **Account needed.** BaseSpace requires each user to log in, so the README rule for
  account-gated data applies (instructions only), and CI cannot fetch it at run time.

## `build.sh` (run by the user on their own download)

`build.sh [--sites VCF] [--regions BED] [--out DIR] SNV_VCF [INDEL_VCF]`

1. Region list: `datasets/_common/regions.bed` (R1-R7, GRCh38, chr-prefixed), converted to each
   input's chromosome naming (read with `tabix -l`). The chr22 HapMap3 backbone is not used.
2. `bcftools view --no-version -R regions --regions-overlap pos`: keep records whose POS is in a
   region (same rule as the core genotype fixture). Header kept as is (no command lines added).
3. Optional `--sites VCF`: also restrict to the chromosome + position sites of a VCF (`-T`).
4. `bgzip`, `tabix -p vcf`; output `<input name>.panel.vcf.gz` + `.tbi` per input.
5. `BUILD_INFO.tsv` (input file names, regions, sites) and `CONTENT_SHA256` (record count and
   sha256 of the decompressed VCF text).

Determinism: no random steps; same input gives the same bytes (checked twice on a fabricated VCF
in the SpliceAI layout, 2026-12-02: identical `sha256sum` of every output file). Size of a real
panel slice: not measured (we do not hold the data); the panel is ~10 Mb of the genome, so well
under 1% of the input.

Tools: `datasets/_common/environment.yml` (`bcftools`, `htslib` tabix/bgzip).

## Format (for the synthetic stand-in)

`SYN_VEP_PLUGIN_OUTPUTS` should ship `spliceai_scores.raw.snv.hg38.vcf.gz` and
`spliceai_scores.raw.indel.hg38.vcf.gz` (+ `.tbi`) with this INFO header line, records for the
fixture's SNVs and indels, and fabricated scores in [0, 1] (two decimals) and positions in
[-50, 50]:

```
##INFO=<ID=SpliceAI,Number=.,Type=String,Description="SpliceAIv1.3 variant annotation. These include delta scores (DS) and delta positions (DP) for acceptor gain (AG), acceptor loss (AL), donor gain (DG), and donor loss (DL). Format: ALLELE|SYMBOL|DS_AG|DS_AL|DS_DG|DS_DL|DP_AG|DP_AL|DP_DG|DP_DL">
```
