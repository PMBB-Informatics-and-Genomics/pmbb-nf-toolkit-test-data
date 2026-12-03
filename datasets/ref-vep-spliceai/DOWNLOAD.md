# REF_VEP_SPLICEAI: how to get the SpliceAI precomputed scores

This repo does not publish the SpliceAI precomputed scores or any subset of them (see
`PROVENANCE.md` for why). Pipeline CI uses a synthetic stand-in VCF with the same `SpliceAI` INFO
header (`SYN_VEP_PLUGIN_OUTPUTS`, kept in the VEP pipeline repo). For real analyses (academic and
not-for-profit use only; other use needs a commercial licence from Illumina):

1. Make a free Illumina account and open the SpliceAI project on BaseSpace:
   <https://basespace.illumina.com/s/otSPW8hnhaZR> (the link in the SpliceAI README,
   <https://github.com/Illumina/SpliceAI>).
2. Download the GRCh38 raw scores: `spliceai_scores.raw.snv.hg38.vcf.gz` and
   `spliceai_scores.raw.indel.hg38.vcf.gz` (tens of GB together).
3. Index them if no index came with them: `tabix -p vcf <file>`.
4. Optional, region panel only (small, for testing):
   `datasets/ref-vep-spliceai/build.sh spliceai_scores.raw.snv.hg38.vcf.gz spliceai_scores.raw.indel.hg38.vcf.gz`.
   It writes `out/spliceai_scores.raw.{snv,indel}.hg38.panel.vcf.gz` + `.tbi`.
5. Put the files in a `spliceai/` folder next to your other VEP plugin data and point the
   pipeline's SpliceAI plugin paths (`snv=`, `indel=`) at them.

`build.sh --help` lists the options (`--sites VCF` keeps only the positions in a VCF, e.g. the
core genotype fixture; `--regions BED` slices other regions).
