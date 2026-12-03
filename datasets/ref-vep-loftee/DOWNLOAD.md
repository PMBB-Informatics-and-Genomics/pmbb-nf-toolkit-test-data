# REF_VEP_LOFTEE: how to get the real LOFTEE PhyloCSF database

The `ref-vep-loftee` release ships everything LOFTEE needs, but its `loftee.sql` (PhyloCSF
scores) is **synthetic**: real Ensembl 113 exon coordinates with made-up scores. The real
GRCh38 `loftee.sql` is posted by the LOFTEE author with no licence, so we don't redistribute it
or a slice of it (see `PROVENANCE.md`). The other files in the release (GERP, ancestral
sequence, plugin code) are real.

For real PhyloCSF output (flags `PHYLOCSF_WEAK`, `PHYLOCSF_UNLIKELY_ORF`; info `ANN_ORF`, `MAX_ORF`,
`PHYLOCSF_TOO_SHORT`):

1. Download `loftee.sql.gz` (about 30 MB, no account needed) from the LOFTEE GRCh38 data
   directory linked in the LOFTEE README (grch38 branch):
   <https://github.com/konradjk/loftee/tree/grch38>
   (direct: <https://personal.broadinstitute.org/konradk/loftee_data/GRCh38/loftee.sql.gz>).
2. Either use it whole: `gunzip loftee.sql.gz` and pass the file as LOFTEE's
   `conservation_file:` (whole-genome analyses should also use LOFTEE's full GERP bigWig and
   `human_ancestor.fa.gz` from the same directory),
3. or make a panel-sized copy with the same layout as the release:
   `datasets/ref-vep-loftee/build.sh --real-phylocsf /path/to/loftee.sql.gz`. Output goes to
   `datasets/ref-vep-loftee/tmp/real-phylocsf/` (gitignored). It is for local use only: don't
   publish it.
