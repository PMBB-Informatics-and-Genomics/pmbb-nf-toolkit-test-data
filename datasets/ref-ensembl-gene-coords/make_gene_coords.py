"""Slice the Ensembl 113 GTF to the region panel and write the gene-coordinate tables.

usage: python3 -I make_gene_coords.py <gtf.gz> <regions.bed> <backbone.bed> <out_dir> <prefix>

Gene set: every GTF `gene` record (all biotypes) on a panel chromosome whose span overlaps a
region in regions.bed (R1-R7) or the chr22 backbone span (first to last backbone SNP).
Writes (sorted by chromosome number, start, end, gene_id):
  <prefix>.genes.tsv              gene_id chromosome seq_region_start seq_region_end gene_symbol
  <prefix>.genes.plink_clump.tsv  gene_id chrom start end gene_symbol
  <prefix>.gtf                    every GTF line of those genes, chr-prefixed, sorted by
                                  (chromosome, start, longest first, GTF order) so a gene line
                                  comes before its transcripts and exons
  <prefix>.genes_per_part.tsv     gene counts per region / backbone (for the manifest)
Coordinates are 1-based inclusive (as in the GTF / BioMart). Chromosomes are chr-prefixed.
A gene with no gene_name gets its gene_id as gene_symbol (whitespace-split readers need a value).
"""
import gzip
import re
import sys

gtf_path, regions_path, backbone_path, out_dir, prefix = sys.argv[1:6]

# parts: (chrom, start1, end1, label) in 1-based inclusive coordinates
parts = []
with open(regions_path) as fh:
    for line in fh:
        f = line.rstrip("\n").split("\t")
        parts.append((f[0], int(f[1]) + 1, int(f[2]), f[3]))
bb_pos = []
bb_chrom = None
with open(backbone_path) as fh:
    for line in fh:
        f = line.rstrip("\n").split("\t")
        bb_chrom = f[0]
        bb_pos.append(int(f[2]))
parts.append((bb_chrom, min(bb_pos), max(bb_pos), "backbone"))
chroms = {p[0] for p in parts}


def chrom_key(c):
    c = c[3:]
    return (0, int(c), "") if c.isdigit() else (1, 0, c)


def to_chr(c):
    return "chrM" if c == "MT" else "chr" + c


attr_re = re.compile(r'(\S+) "([^"]*)"')
header = []
lines = []  # (chrom, start, end, idx, gene_id, text)
genes = {}  # gene_id -> (chrom, start, end, symbol)
biotype = {}
with gzip.open(gtf_path, "rt") as fh:
    for idx, line in enumerate(fh):
        if line.startswith("#"):
            header.append(line)
            continue
        f = line.rstrip("\n").split("\t")
        chrom = to_chr(f[0])
        if chrom not in chroms:
            continue
        attrs = dict(attr_re.findall(f[8]))
        gid = attrs["gene_id"]
        start, end = int(f[3]), int(f[4])
        if f[2] == "gene":
            genes[gid] = (chrom, start, end, attrs.get("gene_name", gid))
            biotype[gid] = attrs.get("gene_biotype", "")
        f[0] = chrom
        lines.append((chrom, start, end, idx, gid, "\t".join(f) + "\n"))

keep = {}
counts = {p[3]: 0 for p in parts}
for gid, (chrom, start, end, sym) in genes.items():
    hit = [p[3] for p in parts if p[0] == chrom and start <= p[2] and end >= p[1]]
    if hit:
        keep[gid] = (chrom, start, end, sym)
        for h in hit:
            counts[h] += 1

rows = sorted(keep.items(), key=lambda kv: (chrom_key(kv[1][0]), kv[1][1], kv[1][2], kv[0]))
with open(f"{out_dir}/{prefix}.genes.tsv", "w") as a, \
        open(f"{out_dir}/{prefix}.genes.plink_clump.tsv", "w") as b:
    a.write("gene_id\tchromosome\tseq_region_start\tseq_region_end\tgene_symbol\n")
    b.write("gene_id\tchrom\tstart\tend\tgene_symbol\n")
    for gid, (chrom, start, end, sym) in rows:
        row = f"{gid}\t{chrom}\t{start}\t{end}\t{sym}\n"
        a.write(row)
        b.write(row)

sel = [x for x in lines if x[4] in keep]
sel.sort(key=lambda x: (chrom_key(x[0]), x[1], -x[2], x[3]))
with open(f"{out_dir}/{prefix}.gtf", "w") as g:
    g.writelines(header)
    g.writelines(x[5] for x in sel)

with open(f"{out_dir}/{prefix}.genes_per_part.tsv", "w") as m:
    for p in parts:
        m.write(f"genes.{p[3]}\t{counts[p[3]]}\n")
    m.write(f"genes.total\t{len(keep)}\n")
    m.write(f"genes.protein_coding\t{sum(1 for g in keep if biotype[g] == 'protein_coding')}\n")
    m.write(f"genes.no_gene_name\t{sum(1 for g, v in keep.items() if v[3] == g)}\n")
    outside = sum(1 for v in keep.values()
                  if not any(p[0] == v[0] and v[1] >= p[1] and v[2] <= p[2] for p in parts))
    m.write(f"genes.crossing_part_boundary\t{outside}\n")
    m.write(f"gtf_lines\t{len(sel)}\n")
