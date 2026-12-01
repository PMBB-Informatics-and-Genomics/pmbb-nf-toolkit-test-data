# pmbb-nf-toolkit-test-data

Public test datasets for the [PMBB nf-toolkit](https://github.com/PMBB-Informatics-and-Genomics) pipelines that are too large to keep inside a pipeline repo.

Every toolkit pipeline must have a public test dataset that runs its main path end to end on a GitHub-hosted runner (overhaul plan P22 / §7a). The pipeline repo holds the dataset under `tests/data/` when it is smaller than about 50 MB. Larger datasets go here: the files are published as **release assets**, and pipeline CI downloads and caches them.

## What belongs here

- Subsets of public references, such as 1000 Genomes chr22.
- Toy references built from public data, such as a small LD panel, a VEP cache cut down to one region, or a toy BESD eQTL file.
- Simulated genotypes, phenotypes and summary statistics.

**Never add anything derived from PMBB data**, not even summary-level data, and not even while this repo is private. Git history and release assets become public when the repo does.

## Layout

The git tree holds the recipe and the provenance for each dataset. The data files themselves are release assets.

```
datasets/
  <dataset-name>/
    build.sh          # rebuilds the dataset from its public sources, deterministically
    PROVENANCE.md     # sources, URLs, licences, versions, and the steps applied
    SHA256SUMS        # checksums of the published release assets
```

`.gitignore` keeps data out of git. It ignores `datasets/*/out/`, so write build output there, and it ignores common genomic and archive formats anywhere in the repo, including every `*.gz` file. To commit a small file that is caught by these rules, such as a gene-location file, add an exception to `.gitignore` (`!datasets/<name>/<file>.gz`) or use `git add -f`.

Each dataset gets its own release, tagged `<dataset-name>-v<N>`, such as `1kg-chr22-subset-v1`. Releases are never edited after publication. To change a dataset, publish `-v<N+1>` and bump the pipelines that use it.

## Using a dataset from pipeline CI

```yaml
- uses: actions/cache@v4
  id: testdata
  with:
    path: tests/data/external
    key: 1kg-chr22-subset-v1
- if: steps.testdata.outputs.cache-hit != 'true'
  run: |
    gh release download 1kg-chr22-subset-v1 \
      --repo PMBB-Informatics-and-Genomics/pmbb-nf-toolkit-test-data \
      --dir tests/data/external
    (cd tests/data/external && sha256sum -c SHA256SUMS)
  env:
    GH_TOKEN: ${{ github.token }}
```

`github.token` can read release assets only while this repo is public. While it is private, a pipeline repo needs a token with read access to this repo.

Each pipeline lists the dataset it uses in the feasibility entry in its own `tests/README.md`: the dataset, its source and licence, its size, the CI runtime, and the §7a option used.

## Adding a dataset

1. Create `datasets/<name>/` with `build.sh` and `PROVENANCE.md`.
2. Run `build.sh` and check that the output fits runner limits. A standard runner has about 14 GB of free disk and a 6 h job limit. CI `core` tests should use far less.
3. Write `SHA256SUMS`, then commit.
4. Publish the release: `gh release create <name>-v1 <files> SHA256SUMS --notes-file datasets/<name>/PROVENANCE.md`.

See [TODO.md](TODO.md) for the datasets still to build.

## Licence

The scripts in this repo are MIT licensed (see [LICENSE](LICENSE)). Each dataset keeps the licence of its source data, which is recorded in its `PROVENANCE.md`.
