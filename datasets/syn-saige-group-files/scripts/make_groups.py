#!/usr/bin/env python3
"""Turn bcftools csq output into SAIGE group files (one per chromosome).

usage: make_groups.py GENES_TSV CSQ_TSV OUT_DIR PREFIX GENE_LIST_SYMBOLS

GENES_TSV  rows from canonical_gff.py: chrom, start, end, gene_id, symbol, region, transcript_id
CSQ_TSV    `bcftools query -f '%CHROM\t%POS\t%ID\t%BCSQ\n'` of the csq-annotated sites
           (variant IDs are chr:pos:ref:alt, as in the core genotypes)

Each variant gets, per canonical transcript (= gene), its most severe class:
  pLoF       stop_gained, frameshift, splice_acceptor, splice_donor, start_lost
  missense   missense, inframe_insertion, inframe_deletion, inframe_altering, stop_lost
  synonymous synonymous
Variants with no such consequence are left out.

Writes, for each chromosome present in GENES_TSV:
  <PREFIX>.<chrom>.txt     SAIGE group file: "<ENSG> var <id> ..." / "<ENSG> anno <class> ..."
                           (space-separated; genes in start order, variants in position order)
plus <PREFIX>.genes.tsv (one row per gene with >= 1 variant), <PREFIX>.variants.tsv
(variant -> gene, class, raw csq consequence) and <PREFIX>.gene_list.txt (ENSG IDs of the
GENE_LIST_SYMBOLS genes, comma-separated, for the gene PheWAS gene_list_file).
Run with python3 -I.
"""
import os
import sys

CLASSES = [  # most severe first
    ("pLoF", {"stop_gained", "frameshift", "splice_acceptor", "splice_donor", "start_lost"}),
    ("missense", {"missense", "inframe_insertion", "inframe_deletion", "inframe_altering", "stop_lost"}),
    ("synonymous", {"synonymous"}),
]
RANK = {c: i for i, (c, _) in enumerate(CLASSES)}


def classify(consequence):
    parts = set(consequence.lstrip("*@").split("&"))
    for cls, terms in CLASSES:
        if parts & terms:
            return cls
    return None


def main():
    genes_tsv, csq_tsv, out_dir, prefix, symbols = sys.argv[1:6]
    genes = []
    tx2gene = {}
    with open(genes_tsv) as fh:
        for line in fh:
            chrom, start, end, gid, sym, rid, tid = line.rstrip("\n").split("\t")
            genes.append(dict(chrom=chrom, start=int(start), end=int(end), gid=gid, sym=sym, rid=rid, tid=tid))
            tx2gene[tid] = gid
    ginfo = {g["gid"]: g for g in genes}

    hits = {}  # (gid, var_id) -> (rank, cls, pos, raw)
    with open(csq_tsv) as fh:
        for line in fh:
            chrom, pos, vid, bcsq = line.rstrip("\n").split("\t")
            if bcsq == ".":
                continue
            for entry in bcsq.split(","):
                f = entry.split("|")
                if len(f) < 3 or f[2] not in tx2gene:
                    continue
                cls = classify(f[0])
                if cls is None:
                    continue
                gid = tx2gene[f[2]]
                key = (gid, vid)
                cand = (RANK[cls], cls, int(pos), f[0])
                if key not in hits or cand < hits[key]:
                    hits[key] = cand

    per_gene = {}
    for (gid, vid), (_, cls, pos, raw) in hits.items():
        per_gene.setdefault(gid, []).append((pos, vid, cls, raw))
    for v in per_gene.values():
        v.sort()

    chroms = []
    for g in genes:
        if g["chrom"] not in chroms:
            chroms.append(g["chrom"])
    for chrom in chroms:
        with open(os.path.join(out_dir, f"{prefix}.{chrom}.txt"), "w") as out:
            for g in sorted((g for g in genes if g["chrom"] == chrom), key=lambda g: (g["start"], g["gid"])):
                vs = per_gene.get(g["gid"])
                if not vs:
                    continue
                out.write(" ".join([g["gid"], "var"] + [v[1] for v in vs]) + "\n")
                out.write(" ".join([g["gid"], "anno"] + [v[2] for v in vs]) + "\n")

    with open(os.path.join(out_dir, f"{prefix}.genes.tsv"), "w") as out:
        out.write("gene_id\tgene_symbol\tchrom\tstart\tend\tregion\tcanonical_transcript\tn_var\tn_pLoF\tn_missense\tn_synonymous\n")
        for g in sorted(genes, key=lambda g: (chroms.index(g["chrom"]), g["start"], g["gid"])):
            vs = per_gene.get(g["gid"])
            if not vs:
                continue
            n = {c: sum(1 for v in vs if v[2] == c) for c, _ in CLASSES}
            out.write("\t".join(map(str, [g["gid"], g["sym"], g["chrom"], g["start"], g["end"], g["rid"], g["tid"],
                                          len(vs), n["pLoF"], n["missense"], n["synonymous"]])) + "\n")

    with open(os.path.join(out_dir, f"{prefix}.variants.tsv"), "w") as out:
        out.write("variant_id\tchrom\tpos\tgene_id\tgene_symbol\tannotation\tcsq_consequence\n")
        rows = []
        for gid, vs in per_gene.items():
            g = ginfo[gid]
            for pos, vid, cls, raw in vs:
                rows.append((chroms.index(g["chrom"]), pos, vid, gid, g["chrom"], g["sym"], cls, raw))
        for r in sorted(rows):
            out.write("\t".join(map(str, [r[2], r[4], r[1], r[3], r[5], r[6], r[7]])) + "\n")

    wanted = symbols.split(",")
    sym2gid = {g["sym"]: g["gid"] for g in genes if g["gid"] in per_gene}
    missing = [s for s in wanted if s not in sym2gid]
    if missing:
        sys.exit(f"gene list symbols without qualifying variants: {missing}")
    with open(os.path.join(out_dir, f"{prefix}.gene_list.txt"), "w") as out:
        for s in wanted:
            out.write(sym2gid[s] + "\n")


if __name__ == "__main__":
    main()
