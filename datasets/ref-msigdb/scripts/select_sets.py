#!/usr/bin/env python3
"""Cut MSigDB down to the gene sets that touch the region panel, plus synthetic stand-ins.

usage: select_sets.py REGIONS_BED GTF_GZ ENTREZ_TSV_GZ RAW_DIR VERSION OUT_DIR PREFIX

Panel genes = Ensembl protein-coding genes (GTF) overlapping a region in REGIONS_BED.
For each collection in COLLECTIONS, a set is a candidate if it has >= MIN_PANEL panel genes
(by symbol) and <= MAX_SIZE members; candidates are ranked by number of panel genes (desc),
then set size (asc), then name, and the top TOP_N are kept with their FULL membership
(Hallmark: all 50 sets, unchanged). The same set names are taken from the entrez GMT.

Synthetic sets (gene IDs drawn from panel genes that have an Entrez ID; ranking by
sha256("<SEED>:<name>:<ensembl id>"), so the draw is the same on any Python version):
  NFTK_NULL_01..05           15 genes each, never a SIGNAL_SET gene or a regions.bed anchor gene
                             (the genes where downstream fixtures plant signal)
  BIOCARTA_NFTK_SYNTH_01..05 stand-ins for BioCarta (not redistributable): 01 = the SIGNAL_SET
                             panel genes + 4 others; 02..05 = 12 random genes. No BioCarta content.

Writes, per collection C:
  PREFIX.C.symbols.gmt  PREFIX.C.entrez.gmt  (GMT: name, description, genes)
  PREFIX.C.entrez.magma.txt                  (MAGMA --set-annot: name, entrez IDs)
and PREFIX.genes.tsv (the panel gene universe) and PREFIX.sets.tsv (one row per set).
Run with python3 -I (inputs are downloaded data).
"""
import gzip
import hashlib
import os
import re
import sys

MIN_PANEL = 2
MAX_SIZE = 200
TOP_N = 20
SEED = "nftk-msigdb-v1"
SIGNAL_SET = "REACTOME_PLASMA_LIPOPROTEIN_ASSEMBLY_REMODELING_AND_CLEARANCE"
# output collection -> source MSigDB files (sub-collections are selected separately, then merged)
SOURCES = ["h.all", "c2.cgp", "c2.cp.pid", "c2.cp.reactome", "c2.cp.wikipathways",
           "c3.mir", "c3.tft", "c5.go.bp"]
MERGED = {"c2.all": ["c2.cgp", "c2.cp.pid", "c2.cp.reactome", "c2.cp.wikipathways"],
          "c3.all": ["c3.mir", "c3.tft"]}
RESTRICTED = re.compile(r"^(KEGG_|BIOCARTA_|ST_)")


def rank_key(*parts):
    return hashlib.sha256(":".join(parts).encode()).hexdigest()


def read_gmt(path):
    sets = {}
    order = []
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 3:
                continue
            sets[f[0]] = (f[1], f[2:])
            order.append(f[0])
    return sets, order


def main():
    regions_bed, gtf, entrez_tsv, raw, version, out_dir, prefix = sys.argv[1:8]
    regions = []
    anchors = set()  # regions.bed column 5: the anchor genes, where pipelines plant signal
    with open(regions_bed) as fh:
        for line in fh:
            c, s, e, rid, anc = line.rstrip("\n").split("\t")[:5]
            regions.append((c, int(s) + 1, int(e), rid))
            anchors.update(anc.split(";"))

    genes = {}  # ensembl id -> dict
    with gzip.open(gtf, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.split("\t", 9)
            if f[2] != "gene" or 'gene_biotype "protein_coding"' not in f[8]:
                continue
            chrom, s, e = "chr" + f[0], int(f[3]), int(f[4])
            for rc, rs, re_, rid in regions:
                if chrom == rc and s <= re_ and e >= rs:
                    gid = re.search(r'gene_id "([^"]+)"', f[8]).group(1)
                    m = re.search(r'gene_name "([^"]+)"', f[8])
                    genes[gid] = dict(gid=gid, sym=m.group(1) if m else "", chrom=chrom, start=s, end=e,
                                      rid=rid, entrez="")
    ent = {}
    with gzip.open(entrez_tsv, "rt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) > 4 and f[0] in genes and f[4] == "EntrezGene":
                ent.setdefault(f[0], set()).add(f[3])
    for gid, ids in ent.items():
        if len(ids) == 1:
            genes[gid]["entrez"] = next(iter(ids))
    panel_syms = {g["sym"] for g in genes.values() if g["sym"]}
    chrom_order = {c: i for i, c in enumerate(dict.fromkeys(r[0] for r in regions))}
    universe = sorted(genes.values(), key=lambda g: (chrom_order[g["chrom"]], g["start"], g["gid"]))

    selected = {}  # source collection -> list of (name, desc_sym, syms, desc_ent, ents)
    rows = []
    for src in SOURCES:
        sym_sets, order = read_gmt(os.path.join(raw, f"{src}.v{version}.symbols.gmt"))
        ent_sets, _ = read_gmt(os.path.join(raw, f"{src}.v{version}.entrez.gmt"))
        if src == "h.all":
            names = order
        else:
            cand = []
            for name in order:
                if RESTRICTED.match(name):
                    continue
                members = sym_sets[name][1]
                k = len(set(members) & panel_syms)
                if k >= MIN_PANEL and len(members) <= MAX_SIZE:
                    cand.append((-k, len(members), name))
            names = [c[2] for c in sorted(cand)[:TOP_N]]
        if src == "c2.cp.reactome" and SIGNAL_SET not in names:
            sys.exit(f"{SIGNAL_SET} not selected")
        out = []
        for name in names:
            d, syms = sym_sets[name]
            de, ents = ent_sets[name]
            out.append((name, d, syms, de, ents))
            rows.append((src, name, len(syms), len(set(syms) & panel_syms),
                         ",".join(sorted(set(syms) & panel_syms)), "MSigDB " + version))
        selected[src] = out

    # synthetic sets
    by_sym = {g["sym"]: g for g in universe if g["sym"] and g["entrez"]}
    signal = [s for s in selected["c2.cp.reactome"] if s[0] == SIGNAL_SET][0][2]
    signal_genes = [by_sym[s] for s in signal if s in by_sym]
    pool = [g for g in universe if g["sym"] and g["entrez"] and g["sym"] not in set(signal) and g["sym"] not in anchors]

    def draw(name, n, exclude=()):
        cands = [g for g in pool if g["gid"] not in exclude]
        return sorted(cands, key=lambda g: rank_key(SEED, name, g["gid"]))[:n]

    synth = {"null": [], "c2.cp.biocarta.synthetic": []}
    for i in range(1, 6):
        name = f"NFTK_NULL_{i:02d}"
        synth["null"].append((name, draw(name, 15)))
    for i in range(1, 6):
        name = f"BIOCARTA_NFTK_SYNTH_{i:02d}"
        if i == 1:
            gs = signal_genes + draw(name, 4)
        else:
            gs = draw(name, 12)
        synth["c2.cp.biocarta.synthetic"].append((name, gs))
    for coll, sets in synth.items():
        out = []
        for name, gs in sets:
            gs = sorted(gs, key=lambda g: g["sym"])
            desc = "synthetic nftk test set (not MSigDB content)"
            out.append((name, desc, [g["sym"] for g in gs], desc, [g["entrez"] for g in gs]))
            rows.append((coll, name, len(gs), len(gs), ",".join(sorted(g["sym"] for g in gs)), "synthetic"))
        selected[coll] = out
    for coll, parts in MERGED.items():
        selected[coll] = [s for p in parts for s in selected[p]]

    for coll, sets in selected.items():
        with open(os.path.join(out_dir, f"{prefix}.{coll}.symbols.gmt"), "w") as a, \
             open(os.path.join(out_dir, f"{prefix}.{coll}.entrez.gmt"), "w") as b, \
             open(os.path.join(out_dir, f"{prefix}.{coll}.entrez.magma.txt"), "w") as c:
            for name, d, syms, de, ents in sets:
                a.write("\t".join([name, d] + syms) + "\n")
                b.write("\t".join([name, de] + ents) + "\n")
                c.write(" ".join([name] + ents) + "\n")

    with open(os.path.join(out_dir, f"{prefix}.genes.tsv"), "w") as fh:
        fh.write("ensembl_gene_id\tgene_symbol\tentrez_id\tchrom\tstart\tend\tregion\n")
        for g in universe:
            fh.write("\t".join(map(str, [g["gid"], g["sym"], g["entrez"], g["chrom"], g["start"], g["end"], g["rid"]])) + "\n")
    with open(os.path.join(out_dir, f"{prefix}.sets.tsv"), "w") as fh:
        fh.write("collection\tset_name\tn_genes\tn_panel_genes\tpanel_genes\tsource\n")
        for r in rows:
            fh.write("\t".join(map(str, r)) + "\n")


if __name__ == "__main__":
    main()
