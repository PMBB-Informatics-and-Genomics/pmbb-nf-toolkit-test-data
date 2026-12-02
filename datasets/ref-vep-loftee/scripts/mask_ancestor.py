#!/usr/bin/env python3
"""Write a full-length ancestral-sequence contig, masked to N outside the panel regions.

LOFTEE looks up the ancestral allele with `samtools faidx <fa> <chrom>:<pos>-<pos>`, so every
contig must keep its real GRCh38 length and coordinates. Bases outside regions.bed become N,
which bgzip compresses to almost nothing.

usage: mask_ancestor.py <ensembl_ancestor_chrom.fa> <regions.bed> <bare chrom, e.g. 22>
                        <expected length> <names, comma-separated, e.g. 22,chr22>
Writes FASTA to stdout (100 bases per line, one record per name, same sequence) and a
summary line to stderr. Run with python3 -I (the input is downloaded, untrusted data).
"""
import sys

LINE = 100


def main() -> None:
    fa, bed, chrom, expected, names = sys.argv[1:6]
    expected_len = int(expected)
    with open(fa, "rb") as fh:
        header = fh.readline()
        if not header.startswith(b">"):
            sys.exit(f"{fa}: not a FASTA file")
        seq = bytearray()
        for line in fh:
            if line.startswith(b">"):
                sys.exit(f"{fa}: more than one record")
            seq += line.strip()
    if len(seq) != expected_len:
        sys.exit(f"{fa}: length {len(seq)} != GRCh38 chr{chrom} length {expected_len}")

    out = bytearray(b"N" * len(seq))
    kept = 0
    with open(bed) as fh:
        for row in fh:
            f = row.rstrip("\n").split("\t")
            if f[0] != f"chr{chrom}":
                continue
            start, end = int(f[1]), int(f[2])  # BED: 0-based, half-open
            out[start:end] = seq[start:end]
            kept += end - start
    if kept == 0:
        sys.exit(f"no regions.bed rows on chr{chrom}")

    w = sys.stdout.buffer
    for name in names.split(","):
        w.write(b">" + name.encode() + b"\n")
        for i in range(0, len(out), LINE):
            w.write(out[i:i + LINE] + b"\n")
    non_n = len(out) - out.count(b"N") - out.count(b"n")
    print(f"chr{chrom}\tlength={len(seq)}\tregion_bases={kept}\tnon_N_bases={non_n}",
          file=sys.stderr)


if __name__ == "__main__":
    main()
