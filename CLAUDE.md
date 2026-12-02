## Project Context
Public test datasets for the PMBB nf-toolkit Nextflow pipelines (overhaul plan P22 / §7a). Every pipeline must run its main path end to end on a GitHub-hosted runner using public data. This repo holds the datasets that are too large for a pipeline repo (> 50 MB) or are shared by 2+ pipeline repos. The git tree holds only recipes and provenance. The data files are published as **release assets**.

The repo is private for now and goes public in Phase 2, before pipeline CI fetches from it. Treat everything committed, including git history and release assets, as public.

## Rules
- Reach 95% confidence before making changes; ask follow-up questions until there.
- Preferred languages: bash and python.
- Git: commits are OK while the repo is private; never push unless I ask in that message. Once the repo is public, no commits unless I ask.
- **No PMBB-derived data, ever**: not de-identified, not summary-level, not even while private. No LPC paths, hostnames, usernames or PMBB identifiers. LPC locations live in the private `pmbb-nf-toolkit-site` repo (`reference_data/test_data_lpc_locations.csv`), joined on `dataset_id`.
- **Reuse before you build**: check `inventory/` and the pipeline repos for an existing dataset first.
- **Data never goes in git.** Build output goes to `datasets/<name>/out/` (gitignored) and is published with `gh release create`. To commit a small file that `.gitignore` catches, add a `!datasets/<name>/<file>` exception.
- **Releases are immutable.** To change a dataset, publish `<name>-v<N+1>` and bump the pipelines that use it. Never edit or replace assets on an existing release.
- `build.sh` must be deterministic: pin source versions/URLs, seed every random step, and fail on error (`set -euo pipefail`). Record every source, licence, version and step in `PROVENANCE.md`.
- Pick the CI version with the inventory's strategy ladder (`inventory/README.md`): synthetic → public subset → toy-built-from-public → public full → fetch-on-the-fly.
- **Data we can't redistribute** (licence forbids it, or the provider requires users to make an account to download): never publish it or a subset of it as a release asset. CI uses a synthetic stand-in with identical headers. For users who want the real data, the dataset folder has a `DOWNLOAD.md` that either links the provider's own download page or gives a short set of steps (≤ 5: make an account, accept terms, which file to fetch, where to put it, then run `build.sh <downloaded file>`). Inventory value: `storage = instructions only`. See README "Data we can't redistribute".
- Real GWAS sumstats: public databases that need no account (NHGRI-EBI GWAS Catalog, Open Targets; prefer CC0) are fine. Not OpenGWAS (account tokens, IP blocks).
- Inventory: edit `inventory/src/*_rows.py`, then run `python3 inventory/src/build.py`. Never hand-edit the generated CSVs, and never hand-edit `pipelines` / `n_pipelines` / `n_usages` (computed from usage).
- When a dataset is added or its status changes, update its inventory row (`current_status`, `current_location`) and tick or add items in `TODO.md`.

## Project Index
- `README.md` - purpose, layout, naming, CI usage snippet, how to add a dataset
- `TODO.md` - repo setup, pre-public checklist, open licence decisions
- `inventory/` - test data inventory (backlog for this repo)
  - `datasets.csv` - one row per dataset (51); build rows with `storage = shared test-data repo release asset`; `instructions only` rows get `DOWNLOAD.md` + `PROVENANCE.md` here, no data
  - `usage.csv` - one row per pipeline × module × param × dataset (125)
  - `src/build.py`, `src/datasets_rows.py`, `src/usage_rows.py` - source of truth for the CSVs
- `datasets/<name>/` - one folder per dataset; `<name>` = `dataset_id` lower-cased with hyphens (`CORE_1KG_HG38_CHR22_GENO` → `core-1kg-hg38-chr22-geno`)
  - `build.sh` - rebuilds the dataset from public sources
  - `PROVENANCE.md` - sources, URLs, licences, versions, steps
  - `SHA256SUMS` - checksums of the published release assets
  - `DOWNLOAD.md` - only for data we can't redistribute
  - `out/` - build output (gitignored)
- `datasets/_common/` - shared download/subset helpers (e.g. the 1000G chr22 base); cache in `_common/cache/` (gitignored)
- Release tags: `<name>-v<N>`

## Runner limits
- A standard GitHub runner has about 14 GB of free disk and a 6 h job limit. `core` CI tests should need far less (aim for minutes and well under 1 GB).

## Local environment (for testing)
- conda env `pmbb-nftk` (python, nf-test, pre-commit, actionlint, shellcheck) for local checks; Claude may install packages into it as needed. Docker is available.
- Run `shellcheck` on every `build.sh`.
- Before finishing, grep new files for `/home`, `/project`, `/static`, cluster hostnames and usernames, and run the overhaul scrub check: `python3 ~/projects/pmbb/pmbb-nf-toolkit/pmbb-nf-toolkit-actions/actions/scrub/scrub_check.py`.
