# REF_VEP_CADD: how to get CADD scores for the VEP CADD plugin

This repo does not publish CADD scores or any subset of them (see `PROVENANCE.md` for why).
Pipeline CI uses a synthetic stand-in with the same header (`SYN_VEP_PLUGIN_OUTPUTS`, kept in the
VEP pipeline repo). For real analyses (free for non-commercial use; commercial use needs a licence,
see <https://cadd.gs.washington.edu/download>), no account is needed:

1. Open the CADD download page, <https://cadd.gs.washington.edu/download>, and accept its terms.
2. Either download the GRCh38 v1.7 files the plugin reads, with their `.tbi`:
   `whole_genome_SNVs.tsv.gz` (~81 GB) and `gnomad.genomes.r4.0.indel.tsv.gz` (1.2 GB) (the
   `_inclAnno` versions work too, but the plugin only reads the scores);
3. or get just the region panel without downloading the whole files:
   `datasets/ref-vep-cadd/build.sh --remote` (remote tabix, ~280 MB, a few minutes), or slice
   files you downloaded with `build.sh whole_genome_SNVs.tsv.gz gnomad.genomes.r4.0.indel.tsv.gz`.
   Output: `out/whole_genome_SNVs.panel.tsv.gz` and `out/gnomad.genomes.r4.0.indel.panel.tsv.gz`
   (+ `.tbi`). `build.sh --remote --verify` checks the content against the committed
   `CONTENT_SHA256`.
4. Put the files and their `.tbi` in a `CADD_GRCh38/` folder next to your other VEP plugin data
   and point the pipeline's CADD plugin paths (`snv=`, `indels=`) at them.

`build.sh --help` lists the options (`--sites VCF` keeps only the positions in a VCF, e.g. the
core genotype fixture; `--regions BED` slices other regions).
