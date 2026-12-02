#!/usr/bin/env python3
"""Build LOFTEE's PhyloCSF SQLite database (`loftee.sql`) for the panel transcripts.

Two modes, same schema and same row set (one row per coding exon of every Ensembl 113
transcript with a CDS that overlaps regions.bed):

  synthetic <gtf.gz> <regions.bed> <out.sql>
      Exon coordinates from the Ensembl 113 GTF, PhyloCSF scores FABRICATED from a seeded hash.
      This is what the release ships (the real loftee.sql has no stated licence; DECISIONS.md).
  real <gtf.gz> <regions.bed> <out.sql> <loftee.sql>
      Copy the real rows for the same transcripts out of LOFTEE's GRCh38 loftee.sql (for users
      who downloaded it; see DOWNLOAD.md). Never published.

LOFTEE reads only `phylocsf_summary` (SELECT * ... WHERE transcript = ? AND exon = ?) and uses
corresponding_orf_score and max_score: < 0 / > 0 give the PHYLOCSF_WEAK / PHYLOCSF_UNLIKELY_ORF
flags, no row gives PHYLOCSF_TOO_SHORT. Run with python3 -I (inputs are downloaded data).
"""
import gzip
import hashlib
import sqlite3
import sys

SEED = "nftk-loftee-phylocsf-v1"

# Schema copied verbatim from LOFTEE's GRCh38 loftee.sql (2022-06-21).
SCHEMA = [
    """CREATE TABLE `phylocsf_summary` (
 `chrom` VARCHAR(5) DEFAULT NULL,
 `start` INT(9) DEFAULT NULL,
 `stop` INT(9) DEFAULT NULL,
 `gene` VARCHAR(15) DEFAULT NULL,
 `transcript` VARCHAR(15) DEFAULT NULL,
 `exon` INT(3) DEFAULT NULL,
 `phase` INT(1) DEFAULT NULL,
 `strand` VARCHAR(1) DEFAULT NULL,
 `corresponding_orf_score` FLOAT DEFAULT NULL,
 `max_score` FLOAT DEFAULT NULL,
 `bases` INT(5) DEFAULT NULL,
 `bases_covered` INT(5) DEFAULT NULL,
 `phylo+0` FLOAT DEFAULT NULL,
 `phylo+1` FLOAT DEFAULT NULL,
 `phylo+2` FLOAT DEFAULT NULL,
 `phylo_0` FLOAT DEFAULT NULL,
 `phylo_1` FLOAT DEFAULT NULL,
 `phylo_2` FLOAT DEFAULT NULL
)""",
    "CREATE UNIQUE INDEX chrom_transcript_exon ON phylocsf_summary (chrom, transcript, exon)",
    "CREATE INDEX transcript_exon ON phylocsf_summary (transcript, exon)",
]
COLS = ["chrom", "start", "stop", "gene", "transcript", "exon", "phase", "strand",
        "corresponding_orf_score", "max_score", "bases", "bases_covered",
        "phylo+0", "phylo+1", "phylo+2", "phylo_0", "phylo_1", "phylo_2"]


def read_regions(path):
    regions = {}
    with open(path) as fh:
        for row in fh:
            f = row.rstrip("\n").split("\t")
            regions.setdefault(f[0], []).append((int(f[1]) + 1, int(f[2])))  # 1-based closed
    return regions


def attr(field, key):
    tag = f'{key} "'
    i = field.find(tag)
    if i < 0:
        return None
    j = field.find('"', i + len(tag))
    return field[i + len(tag):j]


def panel_cds(gtf, regions):
    """CDS segments (chrom, start0, end, gene, transcript, exon, phase, strand) of transcripts
    whose span overlaps a panel region. GTF chrom names are bare; output uses chr names like
    the real loftee.sql."""
    spans, cds = {}, {}
    with gzip.open(gtf, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            chrom = "chr" + f[0]
            if chrom not in regions or f[2] not in ("transcript", "CDS"):
                continue
            tx = attr(f[8], "transcript_id")
            start, end = int(f[3]), int(f[4])
            if f[2] == "transcript":
                spans[tx] = (chrom, start, end)
            else:
                cds.setdefault(tx, []).append(
                    (chrom, start - 1, end, attr(f[8], "gene_id"), tx,
                     int(attr(f[8], "exon_number")), int(f[7]), f[6]))
    keep = []
    for tx, segs in cds.items():
        chrom, s, e = spans[tx]
        if any(s <= re_ and e >= rs for rs, re_ in regions[chrom]):
            keep.extend(segs)
    return sorted(keep, key=lambda r: (r[0], r[1], r[4], r[5]))


def fake_scores(tx, exon, bases):
    """Six frame scores; the annotated frame (phylo+0) is positive for ~85% of exons. Of the
    rest, half have another positive frame (-> PHYLOCSF_UNLIKELY_ORF), half none (-> WEAK)."""
    h = hashlib.sha256(f"{SEED}:{tx}:{exon}".encode()).digest()
    u = [int.from_bytes(h[i:i + 4], "big") / 2**32 for i in range(0, 32, 4)]
    scale = max(bases, 3) * 2.0
    other = [-round(scale * (0.5 + 4 * x), 3) for x in u[1:6]]
    if u[0] < 0.85:
        annotated = round(scale * (0.2 + 2 * u[6]), 3)
    else:
        annotated = -round(scale * (0.1 + u[6]), 3)
        if u[7] < 0.5:
            other[int(u[7] * 10) % 5] = round(scale * (0.1 + u[6]), 3)
    frames = [annotated] + other
    return annotated, max(frames), frames


def main():
    mode, gtf, bed, out = sys.argv[1:5]
    rows = panel_cds(gtf, read_regions(bed))
    con = sqlite3.connect(out)
    con.execute("PRAGMA page_size = 1024")
    for stmt in SCHEMA:
        con.execute(stmt)
    q = f"INSERT INTO phylocsf_summary VALUES ({','.join('?' * len(COLS))})"
    if mode == "synthetic":
        con.execute("CREATE TABLE nftk_provenance (key TEXT PRIMARY KEY, value TEXT)")
        con.executemany("INSERT INTO nftk_provenance VALUES (?, ?)", [
            ("content", "SYNTHETIC PhyloCSF scores (seeded hash), real Ensembl 113 exon coordinates. "
                        "Test fixture only: do not use for analysis."),
            ("seed", SEED),
            ("dataset", "pmbb-nf-toolkit-test-data ref-vep-loftee"),
        ])
        for chrom, s0, e, gene, tx, exon, phase, strand in rows:
            bases = e - s0
            ann, mx, fr = fake_scores(tx, exon, bases)
            con.execute(q, (chrom, s0, e, gene, tx, exon, phase, strand, ann, mx, bases, bases,
                            *fr))
    elif mode == "real":
        src = sqlite3.connect(f"file:{sys.argv[5]}?mode=ro", uri=True)
        txs = sorted({r[4] for r in rows})
        sel = f"SELECT {','.join('`' + c + '`' for c in COLS)} FROM phylocsf_summary WHERE transcript = ?"
        got = []
        for tx in txs:
            got.extend(src.execute(sel, (tx,)).fetchall())
        got.sort(key=lambda r: (r[0], r[1], r[4], r[5]))
        con.executemany(q, got)
        rows = got
    else:
        sys.exit(f"unknown mode {mode}")
    con.commit()
    con.execute("VACUUM")
    con.close()
    n_tx = len({r[4] for r in rows})
    n_gene = len({r[3] for r in rows})
    print(f"{mode}\trows={len(rows)}\ttranscripts={n_tx}\tgenes={n_gene}", file=sys.stderr)


if __name__ == "__main__":
    main()
