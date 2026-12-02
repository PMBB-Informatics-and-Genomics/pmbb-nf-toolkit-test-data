"""Slice the NHGRI-EBI GWAS Catalog associations file to the region panel.

usage: python3 -I slice_catalog.py <catalog.zip> <regions.bed> <backbone.bed> <out.tsv> <manifest.tsv>

Keeps a row when every mapped position (CHR_ID/CHR_POS; multi-SNP rows use ';' or ' x '
separators) lies in a region of regions.bed (0-based half-open BED, so start < POS <= end)
or is a chr22 HapMap3 backbone position. Rows with no mapped position are dropped.
CHR_ID values are chr-prefixed ("22" -> "chr22", "22;22" -> "chr22;chr22").
All other columns and the upstream row order are kept as they are.
"""
import collections
import io
import re
import sys
import zipfile

SEP = re.compile(r"(;| x )")


def main(zpath, regions_bed, backbone_bed, out_tsv, manifest_tsv):
    regions = []
    with open(regions_bed) as fh:
        for line in fh:
            c, s, e, rid = line.rstrip("\n").split("\t")[:4]
            regions.append((c, int(s), int(e), rid))
    backbone = set()
    with open(backbone_bed) as fh:
        for line in fh:
            c, _s, e = line.rstrip("\n").split("\t")[:3]
            backbone.add((c, int(e)))

    def where(chrom, pos):
        for c, s, e, rid in regions:
            if chrom == c and s < pos <= e:
                return rid
        if (chrom, pos) in backbone:
            return "BB"
        return None

    n_in = 0
    kept = collections.Counter()
    traits = collections.defaultdict(set)
    studies = set()
    sig = collections.Counter()
    multi = 0
    with zipfile.ZipFile(zpath) as z:
        names = z.namelist()
        if len(names) != 1:
            sys.exit(f"expected one member in {zpath}, got {names}")
        with io.TextIOWrapper(z.open(names[0]), encoding="utf-8", newline="") as fh, \
                open(out_tsv, "w", encoding="utf-8", newline="") as out:
            header = fh.readline()
            hdr = header.rstrip("\r\n").split("\t")
            ic, ip = hdr.index("CHR_ID"), hdr.index("CHR_POS")
            ipv, itr, ist = hdr.index("P-VALUE"), hdr.index("MAPPED_TRAIT"), hdr.index("STUDY ACCESSION")
            out.write(header)
            for line in fh:
                n_in += 1
                f = line.rstrip("\r\n").split("\t")
                if len(f) != len(hdr):
                    continue
                chroms = [x for x in SEP.split(f[ic]) if x not in (";", " x ")]
                poss = [x for x in SEP.split(f[ip]) if x not in (";", " x ")]
                if not f[ic] or len(chroms) != len(poss) or not all(p.strip().isdigit() for p in poss):
                    continue
                hits = [where("chr" + c.strip(), int(p)) for c, p in zip(chroms, poss)]
                if not all(hits):
                    continue
                # chr-prefix CHR_ID, keeping the separators exactly as upstream
                f[ic] = "".join(x if x in (";", " x ") else "chr" + x for x in SEP.split(f[ic]))
                out.write("\t".join(f) + "\n")
                if len(hits) > 1:
                    multi += 1
                for h in sorted(set(hits)):
                    kept[h] += 1
                    try:
                        if float(f[ipv]) < 5e-8:
                            sig[h] += 1
                    except ValueError:
                        pass
                    if f[itr]:
                        traits[h].add(f[itr])
                studies.add(f[ist])
    total = sum(1 for _ in open(out_tsv, encoding="utf-8")) - 1
    with open(manifest_tsv, "w") as m:
        m.write("key\tvalue\n")
        m.write(f"source_member\t{names[0]}\n")
        m.write(f"source_rows\t{n_in}\n")
        m.write(f"rows_kept\t{total}\n")
        m.write(f"rows_multi_snp\t{multi}\n")
        m.write(f"studies\t{len(studies)}\n")
        for part in [r[3] for r in regions] + ["BB"]:
            m.write(f"rows_{part}\t{kept[part]}\n")
            m.write(f"rows_p_lt_5e-8_{part}\t{sig[part]}\n")
            m.write(f"mapped_traits_{part}\t{len(traits[part])}\n")


if __name__ == "__main__":
    if len(sys.argv) != 6:
        sys.exit(__doc__)
    main(*sys.argv[1:])
