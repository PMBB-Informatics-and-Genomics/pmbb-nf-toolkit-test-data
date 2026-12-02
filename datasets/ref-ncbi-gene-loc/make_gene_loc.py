"""Build a MAGMA-style NCBI build-38 gene location file for the region panel.

usage: python3 -I make_gene_loc.py <feature_table.txt.gz> <regions.bed> <backbone.bed> <out_dir> <prefix>

Source: the NCBI RefSeq annotation feature table. Gene set: `gene` features of class
`protein_coding` placed on the Primary Assembly chromosomes (no alt loci / patches), whose span
overlaps a region in regions.bed (R1-R7) or the chr22 backbone span (first to last backbone SNP).
Writes:
  <prefix>.gene.loc              GeneID chr start end strand symbol (tab-separated, no header;
                                 the MAGMA NCBI38.gene.loc layout), 1-based inclusive, sorted by
                                 chromosome number, start, end, GeneID. Chromosome codes are BARE
                                 numbers (22, not chr22): MAGMA 1.10 rejects 'chr22' ("chromosome
                                 code not recognised"), so the tool's own format wins over the
                                 repo's chr-prefix convention here.
  <prefix>.genes_per_part.tsv    gene counts per region / backbone (for the manifest)
"""
import gzip
import sys

ft_path, regions_path, backbone_path, out_dir, prefix = sys.argv[1:6]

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

genes = {}
with gzip.open(ft_path, "rt") as fh:
    cols = fh.readline().lstrip("# ").rstrip("\n").split("\t")
    ix = {c: i for i, c in enumerate(cols)}
    for line in fh:
        f = line.rstrip("\n").split("\t")
        if (f[ix["feature"]] != "gene" or f[ix["class"]] != "protein_coding"
                or f[ix["assembly_unit"]] != "Primary Assembly" or f[ix["seq_type"]] != "chromosome"):
            continue
        chrom = "chr" + f[ix["chromosome"]]
        if chrom not in chroms:
            continue
        gid = int(f[ix["GeneID"]])
        rec = (chrom, int(f[ix["start"]]), int(f[ix["end"]]), f[ix["strand"]], f[ix["symbol"]])
        if gid in genes and genes[gid] != rec:
            sys.exit(f"GeneID {gid} has two primary-assembly placements: {genes[gid]} {rec}")
        genes[gid] = rec

counts = {p[3]: 0 for p in parts}
keep = []
for gid, (chrom, start, end, strand, sym) in genes.items():
    hit = [p[3] for p in parts if p[0] == chrom and start <= p[2] and end >= p[1]]
    if hit:
        keep.append((int(chrom[3:]), start, end, gid, chrom, strand, sym))
        for h in hit:
            counts[h] += 1
keep.sort()

with open(f"{out_dir}/{prefix}.gene.loc", "w") as out:
    for _, start, end, gid, chrom, strand, sym in keep:
        out.write(f"{gid}\t{chrom[3:]}\t{start}\t{end}\t{strand}\t{sym}\n")

with open(f"{out_dir}/{prefix}.genes_per_part.tsv", "w") as m:
    for p in parts:
        m.write(f"genes.{p[3]}\t{counts[p[3]]}\n")
    m.write(f"genes.total\t{len(keep)}\n")
    outside = sum(1 for k in keep
                  if not any(p[0] == k[4] and k[1] >= p[1] and k[2] <= p[2] for p in parts))
    m.write(f"genes.crossing_part_boundary\t{outside}\n")
