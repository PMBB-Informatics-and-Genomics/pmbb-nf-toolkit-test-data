#!/usr/bin/env python3
"""Write a PRS-CSx-format LD reference ("1kg" layout) from 1000G 30x genotypes.

Run with `python3 -I` (inputs are derived from downloaded data). Called by ../build.sh.

Inputs
  snps.tsv     CHR(int) SNP(rsID) BP REF ALT VID(chr:pos:ref:alt) SEG CM, sorted by CHR, BP.
  geno.traw    plink2 --export A-transpose for those VIDs (all samples).
  samples.tsv  datasets/_common/samples.tsv (sample, population, superpopulation, sex).
Output (in outdir)
  snpinfo_mult_1kg_hm3                     CHR SNP BP A1 A2 FRQ_{AFR,AMR,EAS,EUR,SAS} FLP_{...}
  ldblk_1kg_<pop>/ldblk_1kg_chr<N>.hdf5    blk_<k>/{ldblk (float64 r), snplist (bytes)}
  ldblk_1kg_<pop>/snpinfo_1kg_hm3          CHR SNP BP A1 A2 MAF
  blocks.tsv                               block boundaries shared by every population
  stats.tsv                                counts for the manifest

Conventions (DECISIONS.md, PROVENANCE.md):
  * Multi-population A1/A2 = ALT/REF; FRQ_<pop> = ALT frequency in that population's 100 samples.
  * A SNP is in a population's panel if its minor allele count there is >= --min-mac
    (MAF >= 0.01 at 200 alleles); otherwise FRQ = 0 and FLP = 0, as upstream does.
  * Per-population A1 = that population's minor allele (ALT on a tie); the LD matrix is in that
    coding and FLP_<pop> = +1 if A1 is the ALT allele, else -1 (exercises PRS-CSx's flip logic).
  * r is computed exactly from integer cross-products (no BLAS), then rounded to 6 decimals,
    so output does not depend on thread count or CPU.
  * Blocks: within each segment (one panel region, or one stretch of the chr22 backbone),
    consecutive SNPs are cut into blocks of --min-block..--max-block SNPs at the largest
    genetic-map (cM) gap. One block set for all populations.
"""
import argparse
import os
import sys

import h5py
import numpy as np

POPS = ["AFR", "AMR", "EAS", "EUR", "SAS"]


def read_snps(path):
    rows = []
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        assert header == ["CHR", "SNP", "BP", "REF", "ALT", "VID", "SEG", "CM"], header
        for line in fh:
            c, snp, bp, ref, alt, vid, seg, cm = line.rstrip("\n").split("\t")
            rows.append((int(c), snp, int(bp), ref, alt, vid, seg, float(cm)))
    return rows


def read_traw(path, vids, samples):
    """Return an int8 matrix (n_snps x n_samples) of ALT allele counts, in snps.tsv order."""
    want = {v: i for i, v in enumerate(vids)}
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        assert header[:6] == ["CHR", "SNP", "(C)M", "POS", "COUNTED", "ALT"], header[:6]
        iids = [h.split("_", 1)[1] if "_" in h else h for h in header[6:]]
        assert iids == samples, "traw sample order differs from samples.tsv"
        g = np.full((len(vids), len(samples)), -1, dtype=np.int8)
        seen = 0
        for line in fh:
            f = line.rstrip("\n").split("\t")
            i = want.get(f[1])
            if i is None:
                continue
            if "NA" in f[6:]:
                sys.exit(f"missing genotype at {f[1]}")
            d = np.array(f[6:], dtype=np.int8)
            ref, alt = f[1].split(":")[2], f[1].split(":")[3]
            if f[4] == ref and f[5] == alt:      # COUNTED = REF: convert to ALT count
                d = 2 - d
            elif not (f[4] == alt and f[5] == ref):
                sys.exit(f"unexpected alleles at {f[1]}")
            g[i] = d
            seen += 1
    if seen != len(vids):
        sys.exit(f"traw has {seen} of {len(vids)} SNPs")
    return g


def make_blocks(snps, min_blk, max_blk):
    """Return a list of (start, end) half-open index ranges into snps."""
    blocks = []
    n = len(snps)
    s = 0
    while s < n:
        e = s
        while e < n and snps[e][0] == snps[s][0] and snps[e][6] == snps[s][6]:
            e += 1  # [s, e) is one segment
        cm = [snps[i][7] for i in range(s, e)]
        a = 0
        m = e - s
        while m - a > max_blk:
            lo, hi = a + min_blk, min(a + max_blk, m - min_blk)
            best = max(range(lo, hi + 1), key=lambda i: (cm[i] - cm[i - 1], -i))
            blocks.append((s + a, s + best))
            a = best
        blocks.append((s + a, s + m))
        s = e
    return blocks


def ld_matrix(d):
    """Exact Pearson r for rows of an integer dosage matrix d (k x n)."""
    d = d.astype(np.int64)
    n = d.shape[1]
    sx = d.sum(axis=1)
    sxy = d @ d.T                      # integer matmul: exact, no BLAS
    num = n * sxy - np.outer(sx, sx)
    var = np.diag(num).astype(np.float64)
    r = num.astype(np.float64) / np.sqrt(np.outer(var, var))
    r = np.round(r, 6)
    np.fill_diagonal(r, 1.0)
    return r


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("snps")
    ap.add_argument("traw")
    ap.add_argument("samples")
    ap.add_argument("outdir")
    ap.add_argument("--pops", default=",".join(POPS))
    ap.add_argument("--min-mac", type=int, default=2)
    ap.add_argument("--min-block", type=int, default=100)
    ap.add_argument("--max-block", type=int, default=200)
    a = ap.parse_args()
    build_pops = a.pops.split(",")
    assert all(p in POPS for p in build_pops)

    snps = read_snps(a.snps)
    with open(a.samples) as fh:
        assert fh.readline().rstrip("\n").split("\t")[:3] == ["sample", "population", "superpopulation"]
        samp = [l.rstrip("\n").split("\t") for l in fh]
    sample_ids = [r[0] for r in samp]
    g = read_traw(a.traw, [s[5] for s in snps], sample_ids)

    cols = {p: np.array([r[2] == p for r in samp]) for p in POPS}
    ac = {p: g[:, cols[p]].sum(axis=1).astype(np.int64) for p in POPS}
    an = {p: 2 * int(cols[p].sum()) for p in POPS}
    inpop = {}
    for p in POPS:
        mac = np.minimum(ac[p], an[p] - ac[p])
        inpop[p] = (mac >= a.min_mac) if p in build_pops else np.zeros(len(snps), bool)

    # Keep SNPs that are in at least one built population's panel.
    keep = np.zeros(len(snps), bool)
    for p in build_pops:
        keep |= inpop[p]
    idx = np.flatnonzero(keep)
    snps = [snps[i] for i in idx]
    g = g[idx]
    for p in POPS:
        ac[p] = ac[p][idx]
        inpop[p] = inpop[p][idx]

    blocks = make_blocks(snps, a.min_block, a.max_block)
    os.makedirs(a.outdir, exist_ok=True)
    stats = [("snps", len(snps)), ("blocks", len(blocks)),
             ("block_size_max", max(e - s for s, e in blocks)),
             ("block_size_min", min(e - s for s, e in blocks))]

    with open(os.path.join(a.outdir, "blocks.tsv"), "w") as fh:
        fh.write("CHR\tBLOCK\tSEG\tSTART_BP\tEND_BP\tN_SNPS\n")
        k_by_chr = {}
        for s, e in blocks:
            c = snps[s][0]
            k_by_chr[c] = k_by_chr.get(c, 0) + 1
            fh.write(f"{c}\t{k_by_chr[c]}\t{snps[s][6]}\t{snps[s][2]}\t{snps[e - 1][2]}\t{e - s}\n")

    frq = {}
    flp = {}
    for p in POPS:
        f = ac[p] / an[p]
        frq[p] = np.where(inpop[p], f, 0.0)
        flp[p] = np.where(inpop[p], np.where(f <= 0.5, 1, -1), 0)

    with open(os.path.join(a.outdir, "snpinfo_mult_1kg_hm3"), "w") as fh:
        fh.write("\t".join(["CHR", "SNP", "BP", "A1", "A2"] + [f"FRQ_{p}" for p in POPS]
                           + [f"FLP_{p}" for p in POPS]) + "\n")
        for i, r in enumerate(snps):
            fh.write("\t".join([str(r[0]), r[1], str(r[2]), r[4], r[3]]
                               + [f"{frq[p][i]:.6f}" for p in POPS]
                               + [str(int(flp[p][i])) for p in POPS]) + "\n")

    for p in build_pops:
        pdir = os.path.join(a.outdir, f"ldblk_1kg_{p.lower()}")
        os.makedirs(pdir, exist_ok=True)
        gp = g[:, cols[p]]
        with open(os.path.join(pdir, "snpinfo_1kg_hm3"), "w") as fh:
            fh.write("CHR\tSNP\tBP\tA1\tA2\tMAF\n")
            for i, r in enumerate(snps):
                if not inpop[p][i]:
                    continue
                f = ac[p][i] / an[p]
                a1, a2 = (r[4], r[3]) if flp[p][i] == 1 else (r[3], r[4])
                fh.write(f"{r[0]}\t{r[1]}\t{r[2]}\t{a1}\t{a2}\t{min(f, 1 - f):.6f}\n")
        n_snp = 0
        n_blk = 0
        for c in sorted({r[0] for r in snps}):
            path = os.path.join(pdir, f"ldblk_1kg_chr{c}.hdf5")
            k = 0
            with h5py.File(path, "w", track_order=False) as h5:
                for s, e in blocks:
                    if snps[s][0] != c:
                        continue
                    sel = [i for i in range(s, e) if inpop[p][i]]
                    if not sel:
                        continue
                    k += 1
                    d = gp[sel].astype(np.int64)
                    sign = flp[p][sel].astype(np.int64)
                    d = np.where(sign[:, None] == 1, d, 2 - d)   # count the population's A1
                    r = ld_matrix(d)
                    grp = h5.create_group(f"blk_{k}", track_order=False)
                    grp.create_dataset("ldblk", data=r, compression="gzip", compression_opts=9,
                                       shuffle=True, track_times=False)
                    grp.create_dataset("snplist", data=np.array([snps[i][1].encode() for i in sel]),
                                       compression="gzip", compression_opts=9, track_times=False)
                    n_snp += len(sel)
            n_blk += k
        stats += [(f"{p}.snps", n_snp), (f"{p}.blocks", n_blk)]

    with open(os.path.join(a.outdir, "stats.tsv"), "w") as fh:
        for k, v in stats:
            fh.write(f"{k}\t{v}\n")


if __name__ == "__main__":
    main()
