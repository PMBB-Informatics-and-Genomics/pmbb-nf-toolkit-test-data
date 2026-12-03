# Provenance: `ref-msigdb` (REF_MSIGDB)

MSigDB human gene sets cut down to the sets that touch the region panel's protein-coding genes (each set keeps all its members), in GMT (symbols and Entrez) and MAGMA `--set-annot` format. Also includes 5 synthetic null sets and 5 synthetic BioCarta stand-ins. For post-GWAS `gene_enrichment_magma` and `pathway_enrichment`. BUILD_PLAN step 6.

Release: `ref-msigdb-v1`. Rebuild: `conda run --no-capture-output -n nftk-test-data datasets/ref-msigdb/build.sh` (a few seconds once the inputs are cached; about 30 MB of downloads the first time). `build.sh --verify` rebuilds into a temp dir and diffs against `SHA256SUMS`. `build.sh --out DIR` builds into DIR (used by `syn-postgwas-gene-lists`). Built 2026-12-02.

## Sources

| What | Value |
|---|---|
| MSigDB | v2026.2.Hs (October 2026), https://data.broadinstitute.org/gsea-msigdb/msigdb/release/2026.2.Hs/ |
| Files | `{h.all, c2.cgp, c2.cp.pid, c2.cp.reactome, c2.cp.wikipathways, c3.mir, c3.tft, c5.go.bp}.v2026.2.Hs.{symbols,entrez}.gmt` (16 files; sha256 of each pinned in `build.sh`) |
| MSigDB licence | CC BY 4.0 (MSigDB v6.0-v7.5.1 and v2022.1+), https://www.gsea-msigdb.org/gsea/msigdb_license_terms.jsp. Copyright (c) 2004-2025 Broad Institute, Inc., MIT, and Regents of the University of California. |
| Excluded | **KEGG_LEGACY** (Kanehisa copyright, own licensing policy), **KEGG_MEDICUS** (CC BY-SA 4.0), **BioCarta** (BioCarta copyright, qualified permission to Broad only) and `ST_` (Signaling Transduction KE) sets. These files are never downloaded, and `build.sh` fails if any `KEGG_`/`BIOCARTA_`/`ST_` set (other than the synthetic `BIOCARTA_NFTK_SYNTH_*`) reaches the output. |
| Entrez xrefs | Ensembl 113 `Homo_sapiens.GRCh38.113.entrez.tsv.gz`, https://ftp.ensembl.org/pub/release-113/tsv/homo_sapiens/ (sha256 pinned). Ensembl: no restrictions. |
| Gene coordinates | Ensembl 113 GTF (`_common/cache/panel/`, sha256 `62f1709b…c466`, same file as `ref-ensembl-gene-coords`) |
| Panel | `datasets/_common/regions.bed` R1-R7 (the chr22 backbone is not used here) |

Why it may be redistributed: the collections used are CC BY 4.0, which allows redistribution of adapted material with attribution. The MSigDB website asks visitors to register (free, for usage reporting), but the release files download without an account, and the licence, not the registration page, sets the redistribution terms. Attribution is in this file and travels with the release as `nftk_panel_msigdb.NOTICE.txt`. Cite Subramanian et al. 2005 (PNAS 102:15545), Liberzon et al. 2011 (Bioinformatics 27:1739) and Liberzon et al. 2015 (Cell Systems 1:417).

## Steps (`build.sh` → `scripts/select_sets.py`, run with `python3 -I`)

1. Download the pinned files into `datasets/_common/cache/msigdb/raw/` and check sha256.
2. **Panel gene universe:** Ensembl 113 `protein_coding` genes overlapping R1-R7: 161 genes. Entrez ID from the Ensembl xref table, kept only when it is unique. 7 genes have none (6 novel `ENSG` genes with no symbol, and the `APOC4-APOC2` readthrough).
3. **Selection:** Hallmark: all 50 sets. Each other sub-collection: sets with ≥ 2 panel genes (by symbol) and ≤ 200 members, ranked by panel genes (descending), then size (ascending), then name; the top 20 kept (PID has only 7 that qualify). Full membership is kept, so genes outside the panel stay in the sets, as in real MSigDB. The build fails if `REACTOME_PLASMA_LIPOPROTEIN_ASSEMBLY_REMODELING_AND_CLEARANCE` (the signal set: ANGPTL8, APOB, APOC1, APOC2, APOC4, APOE, LDLR, PCSK9 from the panel) is not selected. The entrez GMT uses the same set names.
4. **Synthetic sets** (description `synthetic nftk test set (not MSigDB content)`), drawn from universe genes that have a symbol and Entrez ID, ranked by `sha256("nftk-msigdb-v1:<set>:<ENSG>")` (no RNG, so stable everywhere):
   - `NFTK_NULL_01..05`: 15 genes each, never a signal-set gene or a `regions.bed` anchor gene. Expected to show no enrichment.
   - `BIOCARTA_NFTK_SYNTH_01..05`: stand-ins for BioCarta, which the pathway-enrichment config lists but which can't be redistributed. `_01` = the 8 signal-set panel genes + 4 others (expected enriched); `_02..05` = 12 random genes.
5. Write the outputs and `SHA256SUMS` (sorted relative paths, from inside `out/`).

## Files (prefix `nftk_panel_msigdb`)

| File | What |
|---|---|
| `.<C>.symbols.gmt`, `.<C>.entrez.gmt` | GMT: name, description (MSigDB URL), members |
| `.<C>.entrez.magma.txt` | MAGMA `--set-annot`: name then Entrez IDs, space-separated |
| `.genes.tsv` | universe: `ensembl_gene_id gene_symbol entrez_id chrom start end region` (chr-prefixed, 1-based) |
| `.sets.tsv` | one row per set: `collection set_name n_genes n_panel_genes panel_genes source` |
| `.NOTICE.txt` | CC BY 4.0 attribution and list of changes |

Collections `<C>` (sets): `h.all` (50), `c2.cgp` (20), `c2.cp.pid` (7), `c2.cp.reactome` (20), `c2.cp.wikipathways` (20), `c3.mir` (20), `c3.tft` (20), `c5.go.bp` (20), `c2.cp.biocarta.synthetic` (5), `null` (5). Merged: `c2.all` = cgp + pid + reactome + wikipathways (67), `c3.all` = mir + tft (40). 187 distinct sets, 40 files, 0.6 MB.

## Caveats

- Real MSigDB has ~35,000 human sets; this subset is for wiring tests and planted-signal checks, not biology. Hallmark is complete and unchanged.
- No KEGG sets at all. A pipeline config that lists KEGG must be given another collection in CI.
- Determinism: plain text, no RNG. `--verify` matched on 2026-12-02.
