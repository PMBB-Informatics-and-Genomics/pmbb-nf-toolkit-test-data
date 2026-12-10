"""Pick the SYN_VEP_INPUT_VCF records: a seeded, per-region, per-class sample of 1000G sites
plus ClinVar P/LP records, inside the panel regions R1-R7.

usage: python3 -I select_variants.py REGIONS_BED EXON_BED KG_TSV CLINVAR_TSV SEED OUT_DIR

  REGIONS_BED  datasets/_common/regions.bed (chrom, 0-based start, end, region id, ...)
  EXON_BED     merged protein-coding exon +-50 bp intervals (chr-prefixed, 0-based)
  KG_TSV       1000G records: chrom pos ref alt (non-symbolic, AC>0 in the 500 samples)
  CLINVAR_TSV  ClinVar P/LP records: chrom pos ref alt clinvar_id clnsig mc (chr-prefixed)
  SEED         string seed; each region x class gets its own random.Random(f"{SEED}:{region}:{class}")

Position classes for 1000G (one class per position, first that applies):
  clinvar    a record at the position matches a ClinVar P/LP record exactly (all kept)
  multi      the position has more than one 1000G record (multiallelic, split)
  indel/snv  the single record is an indel / an SNV; split by exonic (overlaps EXON_BED) or not
ClinVar-only records (P/LP, not in 1000G) are sampled per region as class "clinvar".

Writes OUT_DIR/records.tsv (sorted VCF-ready rows with class info) and OUT_DIR/summary.tsv.
Stdlib only, so the result depends only on the inputs and the seed.
"""
import bisect
import random
import sys

# 1000G positions per region and class (min(target, available) is taken)
TARGETS = {
    "exonic_snv": 300,
    "exonic_indel": 80,
    "nonexonic_snv": 100,
    "nonexonic_indel": 30,
    "multi_exonic": 20,      # multiallelic positions overlapping an exon +-50 bp ...
    "multi": 40,             # ... topped up with non-exonic ones to 40 multiallelic positions
}
CLINVAR_ONLY_PER_REGION = 40  # ClinVar P/LP records that are not in 1000G
MAX_ALLELE_LEN = 50           # ClinVar-only records: REF and ALT at most 50 bp, A/C/G/T only
CHROM_ORDER = {"chr1": 1, "chr2": 2, "chr10": 10, "chr19": 19, "chr22": 22}


def read_regions(path):
    regions = []
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            regions.append((f[0], int(f[1]), int(f[2]), f[3]))
    return regions


def region_of(regions, chrom, pos):
    for c, s, e, rid in regions:
        if c == chrom and s < pos <= e:
            return rid
    return None


class Intervals:
    """Merged, sorted 0-based half-open intervals per chromosome."""

    def __init__(self, path):
        self.starts, self.ends = {}, {}
        with open(path) as fh:
            for line in fh:
                c, s, e = line.split("\t")[:3]
                self.starts.setdefault(c, []).append(int(s))
                self.ends.setdefault(c, []).append(int(e))

    def overlaps(self, chrom, start1, end1):
        """True if the 1-based closed span [start1, end1] overlaps an interval."""
        starts = self.starts.get(chrom)
        if not starts:
            return False
        i = bisect.bisect_right(starts, end1 - 1) - 1  # last interval starting before end1
        return i >= 0 and self.ends[chrom][i] >= start1


def vtype(ref, alt):
    return "snv" if len(ref) == 1 and len(alt) == 1 else "indel"


def sample(seed, region, cls, items, k):
    items = sorted(items)
    if len(items) <= k:
        return items
    return sorted(random.Random(f"{seed}:{region}:{cls}").sample(items, k))


def main(regions_bed, exon_bed, kg_tsv, clinvar_tsv, seed, out_dir):
    regions = read_regions(regions_bed)
    exons = Intervals(exon_bed)

    clinvar = {}
    with open(clinvar_tsv) as fh:
        for line in fh:
            c, p, r, a, cid, sig, mc = line.rstrip("\n").split("\t")
            clinvar[(c, int(p), r, a)] = cid

    # 1000G records grouped by position
    by_pos = {}
    with open(kg_tsv) as fh:
        for line in fh:
            c, p, r, a = line.rstrip("\n").split("\t")
            p = int(p)
            if region_of(regions, c, p) is None or "," in a:
                continue
            by_pos.setdefault((c, p), []).append((r, a))

    def exonic(c, p, r):
        return exons.overlaps(c, p, p + len(r) - 1)

    # classify 1000G positions
    pools = {}  # (region, class) -> [(chrom, pos)]
    for (c, p), recs in by_pos.items():
        rid = region_of(regions, c, p)
        if any((c, p, r, a) in clinvar for r, a in recs):
            cls = "clinvar"
        elif len(recs) > 1:
            cls = "multi_exonic" if any(exonic(c, p, r) for r, _ in recs) else "multi_nonexonic"
        else:
            r, a = recs[0]
            cls = ("exonic_" if exonic(c, p, r) else "nonexonic_") + vtype(r, a)
        pools.setdefault((rid, cls), []).append((c, p))

    chosen = {}  # (chrom, pos, ref, alt) -> (region, source, class)
    summary = []
    for _, _, _, rid in regions:
        picked = {"clinvar": sorted(pools.get((rid, "clinvar"), []))}
        for cls in ("exonic_snv", "exonic_indel", "nonexonic_snv", "nonexonic_indel"):
            picked[cls] = sample(seed, rid, cls, pools.get((rid, cls), []), TARGETS[cls])
        mex = sample(seed, rid, "multi_exonic", pools.get((rid, "multi_exonic"), []), TARGETS["multi_exonic"])
        mnon = sample(seed, rid, "multi_nonexonic", pools.get((rid, "multi_nonexonic"), []),
                      TARGETS["multi"] - len(mex))
        picked["multi"] = sorted(mex + mnon)
        label = {"clinvar": "clinvar", "multi": "multi"}
        for cls, positions in picked.items():
            for c, p in positions:
                for r, a in by_pos[(c, p)]:
                    chosen[(c, p, r, a)] = (rid, "1000G", label.get(cls, cls.split("_")[0]))
        # ClinVar P/LP records not in the 1000G subset
        extra = [k for k in clinvar
                 if region_of(regions, k[0], k[1]) == rid
                 and (k[2], k[3]) not in by_pos.get((k[0], k[1]), [])
                 and len(k[2]) <= MAX_ALLELE_LEN and len(k[3]) <= MAX_ALLELE_LEN
                 and set(k[2] + k[3]) <= set("ACGT") and k[2] != k[3]]
        cv = sample(seed, rid, "clinvar_only", extra, CLINVAR_ONLY_PER_REGION)
        for k in cv:
            chosen.setdefault(k, (rid, "ClinVar", "clinvar"))
        summary.append((rid, {cls: len(v) for cls, v in picked.items()}, len(cv),
                        {cls: len(pools.get((rid, cls), [])) for cls in
                         ("clinvar", "exonic_snv", "exonic_indel", "nonexonic_snv", "nonexonic_indel",
                          "multi_exonic", "multi_nonexonic")},
                        len(extra)))

    # records, sorted
    keys = sorted(chosen, key=lambda k: (CHROM_ORDER[k[0]], k[1], k[2], k[3]))
    pos_count = {}
    for c, p, _, _ in keys:
        pos_count[(c, p)] = pos_count.get((c, p), 0) + 1
    with open(f"{out_dir}/records.tsv", "w") as out:
        out.write("variant_id\tchrom\tpos\tref\talt\tregion\tsource\tclass\ttype\tin_exon50\t"
                  "clinvar_plp\tclinvar_id\tn_records_at_pos\n")
        for k in keys:
            c, p, r, a = k
            rid, src, cls = chosen[k]
            out.write("\t".join([f"{c}_{p}_{r}_{a}", c, str(p), r, a, rid, src, cls, vtype(r, a),
                                 "y" if exonic(c, p, r) else "n",
                                 "y" if k in clinvar else "n", clinvar.get(k, "."),
                                 str(pos_count[(c, p)])]) + "\n")

    # summary per region: records by class / type, and the pools they were drawn from
    with open(f"{out_dir}/summary.tsv", "w") as out:
        cols = ["clinvar", "exonic_snv", "exonic_indel", "nonexonic_snv", "nonexonic_indel", "multi"]
        out.write("region\t" + "\t".join(f"pos_{c}" for c in cols) + "\tclinvar_only_records\t"
                  "records\tsnv_records\tindel_records\tmultiallelic_positions\tclinvar_plp_records\t"
                  "available_" + "\tavailable_".join(
                      ["clinvar", "exonic_snv", "exonic_indel", "nonexonic_snv", "nonexonic_indel",
                       "multi_exonic", "multi_nonexonic", "clinvar_only"]) + "\n")
        tot = None
        for rid, picked, ncv, avail, nextra in summary:
            recs = [k for k in keys if chosen[k][0] == rid]
            npos = {}
            for c, p, _, _ in recs:
                npos[(c, p)] = npos.get((c, p), 0) + 1
            row = [picked[c] for c in cols] + [ncv, len(recs),
                   sum(vtype(k[2], k[3]) == "snv" for k in recs),
                   sum(vtype(k[2], k[3]) == "indel" for k in recs),
                   sum(v > 1 for v in npos.values()),
                   sum(k in clinvar for k in recs)] + list(avail.values()) + [nextra]
            tot = row if tot is None else [x + y for x, y in zip(tot, row)]
            out.write(rid + "\t" + "\t".join(map(str, row)) + "\n")
        out.write("total\t" + "\t".join(map(str, tot)) + "\n")


if __name__ == "__main__":
    if len(sys.argv) != 7:
        sys.exit(__doc__)
    main(*sys.argv[1:])
