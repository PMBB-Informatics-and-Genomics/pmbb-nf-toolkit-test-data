# REF_PRSCSX_LD_PANELS: PRS-CSx LD reference panels (instructions only)

**Storage: instructions only.** No data from these panels is in this repo or its releases.
Download steps: `DOWNLOAD.md`. CI stand-in: `../core-1kg-hg38-panel-prscsx-ld/` (release
`core-1kg-hg38-panel-prscsx-ld-v1`), built here from open 1000 Genomes genotypes in the same
layout. BUILD_PLAN step 8.

## Source

| Item | Value (checked 2026-12-02) |
|---|---|
| Project | PRS-CSx, <https://github.com/getian107/PRScsx> (latest commit `bdf5f30e5e5e9aa9f357ec31b4d0eca7d155e9a8`, 2026-10-09). Same panels as PRS-CS. |
| Download | Dropbox links in the README "Getting Started" section; alternative site <https://personal.broadinstitute.org/hhuang/public/PRS-CSx/Reference/> (`1KG/`, `UKBB/`) |
| Files | `ldblk_{1kg,ukbb}_{afr,amr,eas,eur,sas}.tar.gz` (→ `ldblk_*_chr{1..22}.hdf5` + `snpinfo_*_hm3`), `snpinfo_mult_{1kg,ukbb}_hm3` |
| Sizes | 1KG 3.84–5.60 GB per population; UKBB 4.10–7.37 GB per population; SNP info ~106–108 MB |
| Content | LD matrices (r) for ~1.3M HapMap3 SNPs in LDetect blocks, per superpopulation; GRCh37 positions |
| Samples | 1KG: 1000 Genomes phase 3 superpopulations. UKBB: UK Biobank participants assigned to a superpopulation (AFR 7,507; AMR 687; EAS 2,181; EUR 375,120; SAS 8,412; per the authors' `UKBB_ref.txt` notes) |
| Licence | The repository's MIT licence covers "the Software and associated documentation files". **No licence is stated for the reference panels**, which are hosted outside the repository (Dropbox, Broad personal pages). |

## Why we don't redistribute it

- **No data licence.** The MIT licence is for the code. Without a stated licence for the panels,
  republishing them (even a subset) is not clearly allowed; the repo's rule for an unclear licence
  is `instructions only` with a stand-in (`docs/BUILD_PLAN.md`).
- **The UKBB panels are derived from UK Biobank data**, which is available only to approved
  researchers under the UK Biobank access terms. Summary-level LD derived from it must not be
  republished by us.
- **No need.** LD in PRS-CSx format can be computed from open 1000 Genomes genotypes, so CI uses
  our own panel (`core-1kg-hg38-panel-prscsx-ld`) with identical file names and formats. The
  inventory's other notes still hold: Dropbox and the Broad personal pages are unreliable from CI,
  so CI must not fetch from them.

If the authors later confirm that the 1KG panels may be redistributed, a sliced copy could be
added as a new release; the stand-in would still be preferred for CI (GRCh38, panel-aligned).

## Format (for stand-ins)

From `parse_genet.py` at the commit above:

- `snpinfo_mult_<ref>_hm3`: header `CHR SNP BP A1 A2 FRQ_AFR FRQ_AMR FRQ_EAS FRQ_EUR FRQ_SAS
  FLP_AFR FLP_AMR FLP_EAS FLP_EUR FLP_SAS`, whitespace-separated; `CHR` must be an integer.
  `FRQ_<pop> = 0` means the SNP is not in that population's panel; `FLP_<pop>` (±1, 0 if absent)
  maps the population panel's allele coding to `A1`.
- `ldblk_<ref>_<pop>/ldblk_<ref>_chr<N>.hdf5`: groups `blk_1..blk_K`, each with `ldblk`
  (float64 r matrix) and `snplist` (bytes rsIDs). Blocks and SNPs within them must follow the
  `snpinfo_mult` order (by position) for that population.
- `ldblk_<ref>_<pop>/snpinfo_<ref>_hm3` (`CHR SNP BP A1 A2 MAF`) is shipped upstream but not
  read by PRS-CSx.
