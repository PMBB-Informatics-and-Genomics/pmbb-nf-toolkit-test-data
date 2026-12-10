## Project Context
Public test datasets for the PMBB nf-toolkit Nextflow pipelines (overhaul plan P22 / §7a, in the private `pmbb-nf-toolkit-site` repo). Every pipeline must run its main path end to end on a GitHub-hosted runner using public data. This repo holds the datasets that are too large for a pipeline repo (> 50 MB) or are shared by 2+ pipeline repos. The git tree holds only recipes and provenance. The data files are published as **release assets**.

The repo is public (since 2026-12-03). Everything committed, including git history and release assets, is public. Rulesets block deleting, force-pushing or moving `main` and any tag.

## Rules
- **Decide, record, continue.** Building datasets is meant to run with as little human input as possible. Make choices yourself using the criteria in `docs/BUILD_PLAN.md`, record each in `docs/DECISIONS.md`, and keep going. Stop and ask only for the stop conditions listed in `BUILD_PLAN.md` (making the repo public, anything PMBB-derived, spending money, editing a published release, changes in other repos).
- Work plan: `docs/BUILD_PLAN.md` (order of work, the region panel, done check for each dataset). Decisions log: `docs/DECISIONS.md`.
- Preferred languages: bash and python.
- Git: commit, push to `main` and open/merge PRs freely, public or private (it's a `pmbb-nf-toolkit-*` repo). Conventional commit messages. No force pushes or history rewrites.
- **No PMBB-derived data, ever**: not de-identified, not summary-level, not even while private. No LPC paths, hostnames, usernames or PMBB identifiers. LPC locations live in the private `pmbb-nf-toolkit-site` repo (`reference_data/test_data_lpc_locations.csv`), joined on `dataset_id`.
- **Reuse before you build**: check `inventory/` and the pipeline repos for an existing dataset first.
- **Data never goes in git.** Build output goes to `datasets/<name>/out/` (gitignored) and is published with `gh release create`. To commit a small file that `.gitignore` catches, add a `!datasets/<name>/<file>` exception.
- **Releases are immutable.** To change a dataset, publish `<name>-v<N+1>` and bump the pipelines that use it. Never edit or replace assets on an existing release.
- `build.sh` must be deterministic: pin source versions/URLs, seed every random step, and fail on error (`set -euo pipefail`). Record every source, licence, version and step in `PROVENANCE.md`.
- **Coordinates:** every dataset with coordinates is sliced to the region panel (`datasets/_common/regions.bed` + the chr22 backbone), GRCh38, `chr`-prefixed, Ensembl 113. See BUILD_PLAN.md § D1.
- Pick the CI version with the inventory's strategy ladder (`inventory/README.md`): synthetic → public subset → toy-built-from-public → public full → fetch-on-the-fly.
- **Data we can't redistribute** (licence forbids it, or the provider requires users to make an account to download): never publish it or a subset of it as a release asset. CI uses a synthetic stand-in with identical headers. For users who want the real data, the dataset folder has a `DOWNLOAD.md` that either links the provider's own download page or gives a short set of steps (≤ 5: make an account, accept terms, which file to fetch, where to put it, then run `build.sh <downloaded file>`). Inventory value: `storage = instructions only`. See README "Data we can't redistribute".
- Real GWAS sumstats: public databases that need no account (NHGRI-EBI GWAS Catalog, Open Targets; prefer CC0) are fine. Not OpenGWAS (account tokens, IP blocks).
- Inventory: edit `inventory/src/*_rows.py`, then run `python3 inventory/src/build.py`. Never hand-edit the generated CSVs, and never hand-edit `pipelines` / `n_pipelines` / `n_usages` (computed from usage). The pre-commit hook (`.pre-commit-config.yaml`) and the `inventory` workflow both fail when the CSVs don't match `build.py`'s output.
- When a dataset is added or its status changes, update its inventory row (`current_status`, `current_location`) and tick or add items in `TODO.md`.
- **Overhaul sync.** The overhaul spec, plan and status tracker live only in the private `pmbb-nf-toolkit-site` repo (local clone: `$NFTK_SITE`, by default `../pmbb-nf-toolkit-site`; run `ops/inventory.sh paths` there to see where every clone is): `docs/OVERHAUL_PLAN.md` (§7a covers test data), `docs/plans/2026-10-20-nf-toolkit-overhaul.md` (pipeline lists for Phases 2, 3 and 7) and `docs/PIPELINE_STATUS.md`. Before you add, rename or drop a pipeline in `inventory/src/usage_rows.py`, check it against the plan's pipeline lists. In the same session that you build or publish a dataset, change its status, or open or close a gap a pipeline needs, update the "Test data" column and the log in `PIPELINE_STATUS.md`, then commit and push in `-site`. If something here contradicts the plan, record it in `docs/DECISIONS.md` and flag it in the tracker log rather than editing the plan silently. Don't copy overhaul docs into this repo, because it is public.

## Project Index
- `README.md` - purpose, layout, naming, CI usage snippet, how to add a dataset
- `TODO.md` - repo setup, pre-public checklist, open licence decisions
- `inventory/` - test data inventory (backlog for this repo)
  - `datasets.csv` - one row per dataset (52); build rows with `storage = shared test-data repo release asset`; `instructions only` rows get `DOWNLOAD.md` + `PROVENANCE.md` here, no data
  - `usage.csv` - one row per pipeline × module × param × dataset (132)
  - `src/build.py`, `src/datasets_rows.py`, `src/usage_rows.py` - source of truth for the CSVs
- `datasets/<name>/` - one folder per dataset; `<name>` = `dataset_id` lower-cased with hyphens (`CORE_1KG_HG38_PANEL_GENO` → `core-1kg-hg38-panel-geno`)
  - `build.sh` - rebuilds the dataset from public sources
  - `PROVENANCE.md` - sources, URLs, licences, versions, steps
  - `SHA256SUMS` - checksums of the published release assets
  - `DOWNLOAD.md` - only for data we can't redistribute
  - `out/` - build output (gitignored)
- `datasets/_common/` - shared files: `regions.bed` + `backbone_chr22_hm3.bed` (the region panel), `samples.tsv`, `environment.yml` (tools), downloaders; cache in `_common/cache/` (gitignored)
- `docs/BUILD_PLAN.md` - how to build everything; `docs/DECISIONS.md` - decisions log
- `.github/workflows/build-dataset.yml` - builds (and optionally publishes) one dataset on a GitHub runner
- `.github/workflows/inventory.yml` - runs `inventory/src/build.py` on push/PR and fails if the CSVs are stale
- `.pre-commit-config.yaml` - local hook: regenerates the inventory CSVs when `inventory/` changes
- Release tags: `<name>-v<N>`

## Runner limits
- A standard GitHub runner has about 14 GB of free disk and a 6 h job limit. `core` CI tests should need far less (aim for minutes and well under 1 GB).

## Local environment (for testing)
- **Setting up a machine, and re-running or re-auditing the inventory, start from the private `-site` repo:** its `docs/TEST_DATA_INVENTORY.md` (access, `gh auth`, clones, sources) and `ops/inventory.sh`. If that file wasn't read this session and the task touches the inventory, read it first.
- conda env `nftk-local` (recipe in `-site` `envs/nftk-local/`; older machines may call it `pmbb-nftk`): python, nf-test, pre-commit, actionlint, shellcheck. Claude may install packages into it as needed. Docker is available.
- Run `shellcheck` on every `build.sh`.
- Before finishing, grep new files for `/home`, `/project`, `/static`, cluster hostnames and usernames, and run the overhaul scrub check from this repo's root: `python3 "$NFTK_ACTIONS/actions/scrub/scrub_check.py"` (`pmbb-nf-toolkit-actions` clone; `ops/inventory.sh check` in `-site` runs it for you).
