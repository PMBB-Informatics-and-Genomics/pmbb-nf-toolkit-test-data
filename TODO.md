# TODO

## Repo setup

- [x] Replace `.gitignore` (was the Visual Studio template). Built data and genomic formats are now ignored, so data reaches only release assets, never git.
- [ ] Decide on the shared base for datasets: 1000 Genomes build (GRCh38 30x, NYGC) and the sample subset (for example, about 500 samples across EUR, AFR and EAS for PRS-CSx).
- [ ] Add a `datasets/_common/` script that downloads and subsets the shared 1000G chr22 base once, for the other datasets to reuse.
- [ ] Optional: a CI workflow that runs `build.sh` and checks the result against `SHA256SUMS`, so that the recipes keep working.
- [ ] Make the repo public before the first pipeline CI depends on it (see the README note on tokens). Before that, check every `PROVENANCE.md`.

## Datasets (from the Phase 3 table in the overhaul plan)

Datasets marked *in-repo?* may fit under the 50 MB limit and live in the pipeline repo instead. Decide during that pipeline's M6 step.

| Pipeline | Dataset | §7a option | Status |
|---|---|---|---|
| SAIGE family (pilot) | 1000G chr22 subset + simulated phenotypes; sparse GRM | 1 | [ ] scope |
| Phenotyping (pilot) | synthetic EHR-style tables | 2 | [ ] scope, *in-repo?* |
| PLINK 2.0 GWAS | 1000G chr22 subset + simulated phenotypes (`Test_Data/` simulators) | 1 | [ ] *in-repo?* |
| GWAMA | simulated summary statistics | 2 | [ ] *in-repo?* |
| PLINK Clump | 1000G chr22 subset (shared with GWAS) | 1 | [ ] |
| PLINK2 Score | chr22 genotypes + PGS Catalog score subset | 1 | [ ] |
| ExWAS Meta | simulated gene-level summary statistics | 2 | [ ] *in-repo?* |
| VEP | VEP cache cut to one region | 2 | [ ] |
| PRS-CSx | toy LD panels from 1000G chr22, per ancestry | 2 | [ ] |
| SMR | toy BESD eQTL subset + chr22 LD reference | 2 | [ ] |
| MAGMA | gene-loc file + 1000G chr22 reference subset | 1 | [ ] |
| LDSC family | chr22 LD scores (h2, partitioned h2, rg) | 1 | [ ] |
| MetaXcan | toy prediction-model DB + covariance | 2 | [ ] last; pipeline paused |

For each dataset: `build.sh`, `PROVENANCE.md` (source, licence, version), `SHA256SUMS`, a `<name>-v1` release, and a feasibility entry in the pipeline's `tests/README.md`.

## Open questions

- [ ] VEP cache licence and redistribution terms for a cut-down cache (Ensembl data is open, but confirm and cite).
- [ ] PGS Catalog score licences: pick a score with a permissive licence.
- [ ] eQTL source for SMR (for example, a GTEx or eQTLGen subset) and its redistribution terms.
- [ ] MetaXcan prediction models (PredictDB): redistribution terms, or build a toy model from simulated data.
