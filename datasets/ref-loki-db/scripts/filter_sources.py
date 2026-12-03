"""Cut the LOKI entrez + dbsnp loader inputs down to the region panel.

Writes <out>/entrez/* and <out>/dbsnp/* with the exact file names and formats that
Biofilter 2.4.3's loki/loaders/loki_source_{entrez,dbsnp}.py read, so loki-build.py can run on
them unmodified with --cache-only. Every .gz is a single gzip member (LOKI's zfile() reads only
the first member, so bgzip output would be truncated). Input row order is kept.

Genes: every human gene with a GRCh38 primary-assembly (NC_) placement that overlaps one of
R1-R7 (regions.bed) +/- --pad bp, or the chr22 backbone span (first to last SNP of
backbone_chr22_hm3.bed; the same gene-set rule as ref-ensembl-gene-coords / ref-ncbi-gene-loc).
Genes keep their real coordinates (overlap, not containment). All rows of those genes are kept in
gene_info, gene2refseq, gene_history, gene2ensembl, gene2unigene; uniprot rows are kept for
their RefSeq proteins.

SNPs: dbSNP b151 chromosome-report rows whose (chr, pos) is the POS of a record in the shared
1000G panel subset, or POS+1 for indels (dbSNP reports a deletion at its first deleted base).
Other chromosomes get header-only reports. RsMergeArch rows are kept when rsCurrent is kept.

Run with python3 -I (the inputs are downloaded files).
"""
import argparse
import gzip
import os
import sys

PANEL_CHRS = ("1", "2", "10", "19", "22")
ALL_DBSNP_CHRS = ("1", "2", "3", "4", "5", "6", "7", "8", "9", "10", "11", "12", "13", "14", "15",
                  "16", "17", "18", "19", "20", "21", "22", "X", "Y", "PAR", "MT")
DBSNP_HEADER_LINES = 7


def gz_lines(path):
    with gzip.open(path, "rt", encoding="utf-8", newline="\n") as fh:
        for line in fh:
            yield line


def gz_writer(path):
    # mtime=0 and no file name in the header: byte-identical output
    raw = open(path, "wb")
    return raw, gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0, compresslevel=6)


class Out:
    def __init__(self, path, gz=True):
        self.n = 0
        self.gz = gz
        if gz:
            self.raw, self.fh = gz_writer(path)
        else:
            self.raw, self.fh = None, open(path, "wb")

    def write(self, line, count=True):
        self.fh.write(line.encode("utf-8"))
        if count:
            self.n += 1

    def close(self):
        self.fh.close()
        if self.raw:
            self.raw.close()


def load_regions(path, pad):
    regions = []
    with open(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            chrom = f[0][3:] if f[0].startswith("chr") else f[0]
            regions.append((chrom, max(0, int(f[1]) - pad), int(f[2]) + pad))
    return regions


def load_backbone_span(path):
    lo, hi = None, None
    with open(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            f = line.split("\t")
            if f[0] not in ("chr22", "22"):
                sys.exit("backbone is expected on chr22 only")
            s, e = int(f[1]), int(f[2])
            lo = s if lo is None else min(lo, s)
            hi = e if hi is None else max(hi, e)
    return ("22", lo, hi)


def select_genes(gene2refseq, regions):
    """GeneIDs with a GRCh38 NC_ placement overlapping a (padded) region or the backbone span."""
    nc = {"NC_%06d" % int(c): c for c in PANEL_CHRS}
    keep = set()
    lines = gz_lines(gene2refseq)
    next(lines)
    for line in lines:
        w = line.rstrip("\n").split("\t")
        acc = w[7].rsplit(".", 1)[0]
        if acc not in nc or w[9] == "-" or not w[12].startswith("Reference GRCh38"):
            continue
        chrom = nc[acc]
        start, end = int(w[9]) + 1, int(w[10]) + 1  # LOKI adds 1 to the 0-based interval
        if any(c == chrom and start <= e and end > s for c, s, e in regions):
            keep.add(int(w[1]))
    return keep


def filter_by_gene(src, dst, col, genes, gz=True):
    out = Out(dst, gz)
    opener = gz_lines(src)
    out.write(next(opener), count=False)
    for line in opener:
        w = line.split("\t", col + 1)
        if w[col] != "-" and int(w[col]) in genes:
            out.write(line)
    out.close()
    return out.n


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--regions", required=True)
    ap.add_argument("--backbone", required=True, help="backbone_chr22_hm3.bed")
    ap.add_argument("--pad", type=int, required=True)
    ap.add_argument("--positions", required=True, help="CHROM POS REF ALT of the panel VCF")
    ap.add_argument("--gene-dir", required=True)
    ap.add_argument("--dbsnp-dir", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--counts", required=True)
    a = ap.parse_args()

    ent = os.path.join(a.out, "entrez")
    snp = os.path.join(a.out, "dbsnp")
    os.makedirs(ent, exist_ok=True)
    os.makedirs(snp, exist_ok=True)
    g = lambda name: os.path.join(a.gene_dir, name + ".human.gz")
    counts = []

    # ---- entrez -----------------------------------------------------------------------------
    regions = load_regions(a.regions, a.pad) + [load_backbone_span(a.backbone)]
    genes = select_genes(g("gene2refseq.gz"), regions)
    # keep only genes that gene_info knows (LOKI drops the rest as orphans anyway)
    info_ids = set()
    for line in gz_lines(g("Homo_sapiens.gene_info.gz")):
        if line.startswith("9606\t"):
            info_ids.add(int(line.split("\t", 2)[1]))
    genes &= info_ids
    counts.append(("genes_selected", len(genes)))

    counts.append(("entrez/Homo_sapiens.gene_info.gz",
                   filter_by_gene(g("Homo_sapiens.gene_info.gz"), os.path.join(ent, "Homo_sapiens.gene_info.gz"), 1, genes)))
    # gene2refseq: also collect the protein accessions for the uniprot cut
    proteins = set()
    out = Out(os.path.join(ent, "gene2refseq.gz"))
    lines = gz_lines(g("gene2refseq.gz"))
    out.write(next(lines), count=False)
    for line in lines:
        w = line.split("\t", 7)
        if int(w[1]) in genes:
            out.write(line)
            if w[5] != "-":
                proteins.add(w[5])
    out.close()
    counts.append(("entrez/gene2refseq.gz", out.n))
    counts.append(("entrez/gene_history.gz",
                   filter_by_gene(g("gene_history.gz"), os.path.join(ent, "gene_history.gz"), 1, genes)))
    counts.append(("entrez/gene2ensembl.gz",
                   filter_by_gene(g("gene2ensembl.gz"), os.path.join(ent, "gene2ensembl.gz"), 1, genes)))
    # gene2unigene is read as plain text by the loader
    counts.append(("entrez/gene2unigene",
                   filter_by_gene(g("gene2unigene"), os.path.join(ent, "gene2unigene"), 0, genes, gz=False)))
    out = Out(os.path.join(ent, "gene_refseq_uniprotkb_collab.gz"))
    lines = gz_lines(g("gene_refseq_uniprotkb_collab.gz"))
    out.write(next(lines), count=False)
    for line in lines:
        if line.split("\t", 1)[0] in proteins:
            out.write(line)
    out.close()
    counts.append(("entrez/gene_refseq_uniprotkb_collab.gz", out.n))

    # ---- dbsnp ------------------------------------------------------------------------------
    want = {c: set() for c in PANEL_CHRS}
    with open(a.positions) as fh:
        for line in fh:
            chrom, pos, ref, alt = line.rstrip("\n").split("\t")
            chrom = chrom[3:] if chrom.startswith("chr") else chrom
            pos = int(pos)
            want[chrom].add(pos)
            if len(ref) != len(alt) or alt.startswith("<"):
                want[chrom].add(pos + 1)
    header = None
    rs_kept = set()
    for chrom in PANEL_CHRS:
        lines = gz_lines(os.path.join(a.dbsnp_dir, "chr_%s.txt.gz" % chrom))
        hdr = [next(lines) for _ in range(DBSNP_HEADER_LINES)]
        if not hdr[0].startswith("dbSNP Chromosome Report"):
            sys.exit("unexpected dbSNP header in chr_%s" % chrom)
        header = header or hdr
        out = Out(os.path.join(snp, "chr_%s.txt.gz" % chrom))
        for h in hdr:
            out.write(h, count=False)
        pos_set = want[chrom]
        for line in lines:
            w = line.split("\t", 12)
            if w[6] == chrom and w[11].strip() and int(w[11]) in pos_set:
                out.write(line)
                rs_kept.add(int(w[0]))
        out.close()
        counts.append(("dbsnp/chr_%s.txt.gz" % chrom, out.n))
    for chrom in ALL_DBSNP_CHRS:
        if chrom in PANEL_CHRS:
            continue
        out = Out(os.path.join(snp, "chr_%s.txt.gz" % chrom))
        for h in header:
            out.write(h, count=False)
        out.close()
    out = Out(os.path.join(snp, "RsMergeArch.bcp.gz"))
    for line in gz_lines(os.path.join(a.dbsnp_dir, "RsMergeArch.bcp.gz")):
        w = line.split("\t", 8)
        if len(w) > 6 and w[6].strip() and int(w[6]) in rs_kept:
            out.write(line)
    out.close()
    counts.append(("dbsnp/RsMergeArch.bcp.gz", out.n))
    counts.append(("rs_kept", len(rs_kept)))

    with open(a.counts, "w") as fh:
        for k, v in counts:
            fh.write("%s\t%d\n" % (k, v))


if __name__ == "__main__":
    main()
