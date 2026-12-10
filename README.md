# pmbb-nf-toolkit-test-data

Public test datasets for the [PMBB nf-toolkit](https://github.com/PMBB-Informatics-and-Genomics) pipelines that are too large to keep inside a pipeline repo.

Every toolkit pipeline must have a public test dataset that runs its main path end to end on a GitHub-hosted runner (overhaul plan P22 / §7a). The pipeline repo holds the dataset under `tests/data/` only when that pipeline alone uses it and it is 50 MB or less in total. Larger datasets, and any dataset two or more pipeline repos use, go here. Before building anything new, check `inventory/` and the other pipeline repos for an existing dataset to reuse (overhaul plan §7a, "Reuse before you build"). Their files are published here as **release assets**, and pipeline CI downloads and caches them.

## Inventory

[`inventory/`](inventory/README.md) lists every test input and reference dataset the pipelines need: 52 datasets and 132 pipeline usages across 30 pipelines, each with its source, licence, size, build recipe and where its CI version should live. Pipelines are named by the public repo they live in or will become (`pmbb-nf-toolkit-<x>`); each post-GWAS module (LDSC, locus definition, gene enrichment, …) is its own pipeline. It is the backlog for this repo. Rows with `storage = shared test-data repo release asset` are built here. Rows with `storage = instructions only` get a folder here with `DOWNLOAD.md` and `PROVENANCE.md` but no data (see "Data we can't redistribute"). The rest live in the pipeline repos.

## What belongs here

- Subsets of public references, such as 1000 Genomes chr22.
- Toy references built from public data, such as a small LD panel, a VEP cache cut down to one region, or a toy BESD eQTL file.
- Simulated genotypes, phenotypes and summary statistics.

**Never add anything derived from PMBB data**, not even summary-level data. This repo is public, including its git history and release assets.

## Data we can't redistribute

Some data can't be published here, even as a small subset. Either its licence forbids redistribution (CADD, SpliceAI and dbNSFP, for example), or the provider requires each user to make their own account and download it themselves. For such data:

- **Never publish it, or any subset of it, as a release asset.**
- **CI uses a synthetic stand-in** with identical headers and formats (the inventory's strategy ladder, step 1), so pipeline tests never need the real data.
- **Users who want the real data get instructions, not files.** The dataset folder has a `DOWNLOAD.md` instead of release assets. It either links the provider's own download page, or gives a short set of steps: make an account, accept the terms, which file to download, where to save it, and, if the pipeline needs a subset, `build.sh <downloaded file>` to cut it locally. Keep it to about five steps. If it needs more, link the provider's page instead of copying it, since copied steps go stale.
- `PROVENANCE.md` still records the source, version and licence, and says why the data isn't redistributed.
- In the inventory these rows have `storage = instructions only`.

Public databases that need no account are fine to subset. For example, GWAS summary statistics can come from the NHGRI-EBI GWAS Catalog or Open Targets (check each study's licence; prefer CC0).

## Layout

The git tree holds the recipe and the provenance for each dataset. The data files themselves are release assets.

```
datasets/
  <dataset-name>/
    build.sh          # rebuilds the dataset from its public sources, deterministically
    PROVENANCE.md     # sources, URLs, licences, versions, and the steps applied
    SHA256SUMS        # checksums of the published release assets
    DOWNLOAD.md       # only for data we can't redistribute (see "Data we can't redistribute")
```

`.gitignore` keeps data out of git. It ignores `datasets/*/out/`, so write build output there, and it ignores common genomic and archive formats anywhere in the repo, including every `*.gz` file. To commit a small file that is caught by these rules, such as a gene-location file, add an exception to `.gitignore` (`!datasets/<name>/<file>.gz`) or use `git add -f`.

The dataset name is the inventory's `dataset_id` in lower case with hyphens, so `CORE_1KG_HG38_PANEL_GENO` is built in `datasets/core-1kg-hg38-panel-geno/`. Each dataset gets its own release, tagged `<dataset-name>-v<N>`, such as `core-1kg-hg38-panel-geno-v1`. Releases are never edited after publication. To change a dataset, publish `-v<N+1>` and bump the pipelines that use it.

## Using a dataset from pipeline CI

```yaml
- uses: actions/cache@v4
  id: testdata
  with:
    path: tests/data/external
    key: core-1kg-hg38-panel-geno-v1
- if: steps.testdata.outputs.cache-hit != 'true'
  run: |
    gh release download core-1kg-hg38-panel-geno-v1 \
      --repo PMBB-Informatics-and-Genomics/pmbb-nf-toolkit-test-data \
      --dir tests/data/external
    (cd tests/data/external && sha256sum -c SHA256SUMS)
  env:
    GH_TOKEN: ${{ github.token }}
```

The repo is public, so pipeline CI downloads release assets by URL with no token.

Each pipeline lists the dataset it uses in the feasibility entry in its own `tests/README.md`: the dataset, its source and licence, its size, the CI runtime, and the §7a option used.

## Adding a dataset

1. Pick a row from `inventory/datasets.csv`. Create `datasets/<name>/` with `build.sh` (following the row's `build_recipe`) and `PROVENANCE.md`.
2. Run `build.sh` and check that the output fits runner limits. A standard runner has about 14 GB of free disk and a 6 h job limit. CI `core` tests should use far less.
3. Write `SHA256SUMS`, then commit.
4. Publish the release: `gh release create <name>-v1 <files> SHA256SUMS --notes-file datasets/<name>/PROVENANCE.md`.
5. Update the row in `inventory/src/datasets_rows.py` (`current_status`, `current_location`) and run `python3 inventory/src/build.py`. Maintainers: setting up a machine and re-auditing the inventory start from the private `pmbb-nf-toolkit-site` repo. Run `pre-commit install` once per clone: the hook then runs `build.py` whenever `inventory/` changes and stops the commit until the regenerated CSVs are staged. The `inventory` workflow checks the same thing on every push and PR.

The full build plan, including the region panel every dataset is sliced to, is [docs/BUILD_PLAN.md](docs/BUILD_PLAN.md). Decisions are logged in [docs/DECISIONS.md](docs/DECISIONS.md). See [TODO.md](TODO.md) for repo setup and open questions.

## Licence

The scripts in this repo are MIT licensed (see [LICENSE](LICENSE)). Each dataset keeps the licence of its source data, which is recorded in its `PROVENANCE.md`.
