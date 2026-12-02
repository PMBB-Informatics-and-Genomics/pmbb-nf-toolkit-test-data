#!/usr/bin/env python3
"""Subset PredictDB (GTEx v8 MASHR) models to the region panel.

Usage (run with python3 -I; the inputs are downloaded, untrusted data):
  filter_models.py models  REGIONS_BED IN_DB IN_COV OUT_DB OUT_COV OUT_GENES
  filter_models.py mxcov   REGIONS_BED GENE_LIST IN_COV OUT_COV
  filter_models.py census  REGIONS_BED IN_DB [IN_DB ...]

models: keep every gene whose model weights ALL lie inside regions.bed (R1-R7), unchanged.
        Writes a fresh sqlite db with the upstream schema (tables + indexes), rows sorted,
        the per-tissue S-PrediXcan covariance rows for those genes (text, upstream row order),
        and the kept gene IDs (one per line, sorted).
mxcov:  keep S-MultiXcan covariance rows whose GENE is in GENE_LIST and whose two variants
        are both inside regions.bed (text, upstream row order).
census: print, per region, the number of genes with >= 1 weight in it and with all weights
        in it, over all the given dbs (TSV on stdout).

varID format: chr<N>_<POS>_<REF>_<ALT>_b38 (1-based POS). regions.bed is 0-based half-open.
"""
import gzip
import sqlite3
import sys


def read_regions(path):
    regions = []
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            regions.append((f[0], int(f[1]), int(f[2]), f[3]))
    return regions


def region_of(varid, regions):
    parts = varid.split("_")
    chrom, pos = parts[0], int(parts[1])
    for c, s, e, rid in regions:
        if chrom == c and s < pos <= e:
            return rid
    return None


def gene_regions(con, regions):
    """gene -> (n weights, set of region ids, n weights outside the panel)."""
    out = {}
    for gene, varid in con.execute("SELECT gene, varID FROM weights"):
        n, rs, n_out = out.get(gene, (0, set(), 0))
        r = region_of(varid, regions)
        if r is None:
            n_out += 1
        else:
            rs.add(r)
        out[gene] = (n + 1, rs, n_out)
    return out


def copy_subset(in_db, out_db, genes):
    src = sqlite3.connect(f"file:{in_db}?mode=ro", uri=True)
    dst = sqlite3.connect(out_db)
    schema = src.execute(
        "SELECT type, name, tbl_name, sql FROM sqlite_master "
        "WHERE sql IS NOT NULL AND name NOT LIKE 'sqlite_%' ORDER BY type DESC, name"
    ).fetchall()
    tables = [r for r in schema if r[0] == "table"]
    indexes = [r for r in schema if r[0] == "index"]
    names = {t[1] for t in tables}
    if not {"weights", "extra"} <= names:
        sys.exit(f"unexpected schema in {in_db}: {sorted(names)}")
    for _, _, _, sql in tables:
        dst.execute(sql)
    keep = sorted(genes)
    src.execute("CREATE TEMP TABLE keep(gene TEXT PRIMARY KEY)")
    src.executemany("INSERT INTO keep VALUES (?)", [(g,) for g in keep])
    for _, name, _, _ in tables:
        cols = [r[1] for r in src.execute(f'PRAGMA table_info("{name}")')]
        collist = ", ".join(f'"{c}"' for c in cols)
        if "gene" in cols:
            rows = src.execute(
                f'SELECT {collist} FROM "{name}" WHERE gene IN (SELECT gene FROM keep) '
                f"ORDER BY {collist}"
            ).fetchall()
        else:  # small metadata tables (if any): copy whole
            rows = src.execute(f'SELECT {collist} FROM "{name}" ORDER BY {collist}').fetchall()
        ph = ", ".join("?" for _ in cols)
        dst.executemany(f'INSERT INTO "{name}" ({collist}) VALUES ({ph})', rows)
    for _, _, _, sql in indexes:
        dst.execute(sql)
    dst.commit()
    dst.execute("VACUUM")
    dst.close()
    src.close()


def filter_cov(in_cov, out_cov, genes, regions=None):
    n = 0
    with gzip.open(in_cov, "rt") as fh, open(out_cov, "w") as out:
        header = fh.readline()
        if header.split()[:4] != ["GENE", "RSID1", "RSID2", "VALUE"]:
            sys.exit(f"unexpected covariance header in {in_cov}: {header!r}")
        out.write(header)
        for line in fh:
            f = line.split(" ", 3)
            if f[0] not in genes:
                continue
            if regions is not None and (
                region_of(f[1], regions) is None or region_of(f[2], regions) is None
            ):
                continue
            out.write(line)
            n += 1
    return n


def main(argv):
    mode = argv[1]
    if mode == "models":
        regions_bed, in_db, in_cov, out_db, out_cov, out_genes = argv[2:8]
        regions = read_regions(regions_bed)
        con = sqlite3.connect(f"file:{in_db}?mode=ro", uri=True)
        gr = gene_regions(con, regions)
        con.close()
        genes = {g for g, (n, rs, n_out) in gr.items() if n_out == 0}
        partial = sum(1 for g, (n, rs, n_out) in gr.items() if rs and n_out)
        copy_subset(in_db, out_db, genes)
        n_cov = filter_cov(in_cov, out_cov, genes)
        with open(out_genes, "w") as fh:
            fh.writelines(g + "\n" for g in sorted(genes))
        n_w = sum(gr[g][0] for g in genes)
        print(f"genes\t{len(genes)}\tweights\t{n_w}\tcov_rows\t{n_cov}\tpartial_dropped\t{partial}")
    elif mode == "mxcov":
        regions_bed, gene_list, in_cov, out_cov = argv[2:6]
        regions = read_regions(regions_bed)
        with open(gene_list) as fh:
            genes = {line.strip() for line in fh if line.strip()}
        print(f"cov_rows\t{filter_cov(in_cov, out_cov, genes, regions)}")
    elif mode == "census":
        regions_bed, dbs = argv[2], argv[3:]
        regions = read_regions(regions_bed)
        any_in, all_in = {}, {}
        for db in dbs:
            con = sqlite3.connect(f"file:{db}?mode=ro", uri=True)
            for g, (n, rs, n_out) in gene_regions(con, regions).items():
                for r in rs:
                    any_in.setdefault(r, set()).add(g)
                    if n_out == 0 and len(rs) == 1:
                        all_in.setdefault(r, set()).add(g)
            con.close()
        print("region\tgenes_with_weight_in_region\tgenes_fully_in_region")
        for _, _, _, rid in regions:
            print(f"{rid}\t{len(any_in.get(rid, ()))}\t{len(all_in.get(rid, ()))}")
    else:
        sys.exit(__doc__)


if __name__ == "__main__":
    main(sys.argv)
