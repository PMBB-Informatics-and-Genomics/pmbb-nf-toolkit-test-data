#!/usr/bin/env python3
"""Cut an Ensembl GFF3 down to canonical protein-coding transcripts of genes in the panel.

usage: canonical_gff.py REGIONS_BED OUT_GFF3 OUT_GENES_TSV < Homo_sapiens.GRCh38.<rel>.chromosome.<N>.gff3

- Keeps protein_coding genes that overlap a region in REGIONS_BED (chr-prefixed, 0-based start),
  their single transcript tagged Ensembl_canonical (biotype protein_coding), and that
  transcript's exon / CDS / UTR rows. Everything else is dropped.
- Seqids are rewritten to chr-prefixed names ("1" -> "chr1"), to match the core genotypes.
- Writes OUT_GENES_TSV rows (no header): chrom, start, end, gene_id, symbol, region, transcript_id.
Run with python3 -I (the GFF3 is downloaded data).
"""
import sys


def attrs(col9):
    out = {}
    for kv in col9.rstrip("\n").split(";"):
        if "=" in kv:
            k, v = kv.split("=", 1)
            out[k] = v
    return out


def main():
    regions_bed, out_gff, out_genes = sys.argv[1:4]
    regions = []
    with open(regions_bed) as fh:
        for line in fh:
            c, s, e, rid = line.rstrip("\n").split("\t")[:4]
            regions.append((c, int(s) + 1, int(e), rid))  # 1-based inclusive

    def region_of(chrom, start, end):
        for c, s, e, rid in regions:
            if c == chrom and start <= e and end >= s:
                return rid
        return None

    rows = []
    for line in sys.stdin:
        if line.startswith("#") or not line.strip():
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) != 9:
            continue
        f[0] = f[0] if f[0].startswith("chr") else "chr" + f[0]
        rows.append(f)

    genes = {}  # gene ID attr -> (row, region)
    for f in rows:
        if f[2] != "gene":
            continue
        a = attrs(f[8])
        if a.get("biotype") != "protein_coding":
            continue
        rid = region_of(f[0], int(f[3]), int(f[4]))
        if rid:
            genes[a["ID"]] = (f, rid, a)

    tx = {}  # transcript ID attr -> gene ID attr
    for f in rows:
        if f[2] not in ("mRNA", "transcript"):
            continue
        a = attrs(f[8])
        tags = a.get("tag", "").split(",")
        if a.get("Parent") in genes and "Ensembl_canonical" in tags and a.get("biotype") == "protein_coding":
            tx[a["ID"]] = a["Parent"]
    by_gene = {}
    for t, g in tx.items():
        by_gene.setdefault(g, []).append(t)
    for g, ts in by_gene.items():
        if len(ts) != 1:
            sys.exit(f"gene {g} has {len(ts)} canonical transcripts")

    keep_tx = set(tx)
    keep_genes = set(tx.values())
    with open(out_gff, "w") as og:
        og.write("##gff-version 3\n")
        for f in rows:
            a = attrs(f[8])
            if (f[2] == "gene" and a.get("ID") in keep_genes) or \
               (f[2] in ("mRNA", "transcript") and a.get("ID") in keep_tx) or \
               (f[2] in ("exon", "CDS", "five_prime_UTR", "three_prime_UTR") and a.get("Parent") in keep_tx):
                og.write("\t".join(f) + "\n")
    with open(out_genes, "w") as on:
        for gid in sorted(keep_genes, key=lambda g: (int(genes[g][0][3]), genes[g][2]["gene_id"])):
            f, rid, a = genes[gid]
            t = [k for k, v in tx.items() if v == gid][0]
            on.write("\t".join([f[0], f[3], f[4], a["gene_id"], a.get("Name", a["gene_id"]), rid,
                                t.split(":", 1)[1]]) + "\n")


if __name__ == "__main__":
    main()
