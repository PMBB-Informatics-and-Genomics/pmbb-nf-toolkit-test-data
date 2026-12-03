# REF_VEP_DBNSFP: how to get dbNSFP for the VEP dbNSFP plugin

This repo does not publish dbNSFP or any subset of it (see `PROVENANCE.md` for why). Pipeline CI
uses a synthetic stand-in with the same header (`SYN_VEP_PLUGIN_OUTPUTS`, kept in the VEP
pipeline repo). For real analyses, download dbNSFP yourself:

1. Register on the dbNSFP download page, <https://www.dbnsfp.org/download>, with your
   institutional email (academic and non-commercial use; CC BY-NC-ND 4.0). You get an access code.
   Commercial use needs a paid licence: <https://www.dbnsfp.org/license>.
2. Use "Request download" with that email and code, and download either the full zip
   (`dbNSFP<version>.zip`, ~50 GB) or the single tabix-indexed GRCh38 file made for VEP (plus its
   `.tbi`). The pipelines are configured for 4.9a (`dbNSFP4.9a/dbNSFP4.9a_grch38.gz`); 5.x keeps
   the same table format.
3. Make the file the plugin reads:
   - whole genome, from the zip: follow the recipe in the plugin's documentation
     (<https://github.com/Ensembl/VEP_plugins/blob/release/113/dbNSFP.pm>, "For release 4.x"), or
     use the provider's VEP-ready file as is;
   - region panel only (small, for testing): `datasets/ref-vep-dbnsfp/build.sh dbNSFP4.9a.zip`
     (or `build.sh <VEP-ready file>.gz`). It writes `out/dbNSFP4.9a_grch38.panel.gz` + `.tbi`.
4. Put the file and its `.tbi` in a `dbNSFP<version>/` folder next to your other VEP plugin data
   and point the pipeline's dbNSFP plugin path at it. Keep `dbNSFP<version>` in the file name: the
   plugin reads the version from it.

`build.sh --help` lists the options (`--sites VCF` keeps only the positions in a VCF, e.g. the
core genotype fixture; `--regions BED` slices other regions).
