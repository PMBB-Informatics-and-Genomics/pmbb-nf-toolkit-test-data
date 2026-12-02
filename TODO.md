# TODO

The list of datasets to build is [`inventory/datasets.csv`](inventory/datasets.csv). Build the rows with `storage = shared test-data repo release asset` here, and write `DOWNLOAD.md` + `PROVENANCE.md` (no data) for rows with `storage = instructions only`. This file tracks only repo setup and open decisions.

## Repo setup

- [x] Replace `.gitignore` (was the Visual Studio template). Built data and genomic formats are now ignored, so data reaches only release assets, never git.
- [x] Move the test data inventory here from the workbench, with LPC paths and internal findings removed.
- [ ] Pick the shared chr22 window (see the inventory's "Overlap" section). Every reference slice must overlap it.
- [ ] Add a `datasets/_common/` script that downloads and subsets the shared 1000G chr22 base once, for the other datasets to reuse.
- [ ] Optional: a CI workflow that runs each `build.sh` and checks the result against `SHA256SUMS`, so that the recipes keep working.
- [ ] Optional: a CI job that runs `inventory/src/build.py` and the overhaul scrub check on every push.

## Before making the repo public

- [ ] Check every `PROVENANCE.md` and every release asset: public sources only, nothing PMBB-derived.
- [ ] `inventory/usage.csv` names repos that are not published (`achilles-tendinopathy-post-gwas`, `predixcan-pmbbv4`). Decide whether those names can be public, or replace them with generic labels.
- [ ] Run the overhaul scrub check over the whole repo.

## Open decisions

- [x] Small-dataset limit: 50 MB total per in-repo dataset (decided 2026-12-01; inventory README and overhaul plan updated).
- [ ] VEP cache licence and redistribution terms for a cut-down cache.
- [ ] PRS-CSx LD panels: redistribution terms are unstated. Ask the authors or fetch from the Broad mirror.
- [ ] PGS Catalog score licences: pick a score with a permissive licence.
- [ ] Phecode definitions (PhecodeX has no licence): keep toy CSVs until it is clarified.
