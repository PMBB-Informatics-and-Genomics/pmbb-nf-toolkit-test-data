# REF_PRSCSX_LD_PANELS: how to get the real PRS-CSx LD reference panels

This repo does not publish the PRS-CSx LD panels or any subset of them (see `PROVENANCE.md` for
why). CI uses our own stand-in, `core-1kg-hg38-panel-prscsx-ld` (same file layout, built from
open 1000 Genomes data over the region panel). For real analyses, download the panels from the
authors:

1. Open the PRS-CSx README, "Getting Started":
   <https://github.com/getian107/PRScsx#getting-started>. It links each panel on Dropbox, and an
   alternative download site (<https://personal.broadinstitute.org/hhuang/public/PRS-CSx/Reference/>)
   for regions without Dropbox access. No account is needed.
2. Download the populations you need (`ldblk_1kg_<pop>.tar.gz`, 3.8–5.6 GB each, or the UK Biobank
   `ldblk_ukbb_<pop>.tar.gz`, 4.1–7.4 GB each) and the matching SNP info file
   (`snpinfo_mult_1kg_hm3` or `snpinfo_mult_ukbb_hm3`, ~106 MB).
3. Put them in one directory and extract the tarballs there
   (`tar -xzf ldblk_1kg_eur.tar.gz`, …). The directory should then hold `snpinfo_mult_1kg_hm3`
   and `ldblk_1kg_<pop>/`.
4. Pass that directory to the pipeline as `ld_directory` (PRScsx `--ref_dir`) and set
   `ld_panel_type` to `1kg` or `ukbb` to match.

Note: the upstream panels use **GRCh37** positions and HapMap3 rsIDs. The PRScsx pipeline maps
them to GRCh38 with its own b37/b38 map (`REF_PRSCSX_SNPINFO_B37_B38_MAP`).
