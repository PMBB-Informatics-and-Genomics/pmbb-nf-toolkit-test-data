"""Smoke test: Biofilter 2.4.3 annotates key panel positions from the mini LOKI database.

usage: python3 -I check_db.py <biofilter_src_dir> <loki.db> <workdir>

Runs biofilter.py exactly as the toolkit's BIOFILTER_POSITIONS process does
(--position-file "chr label pos", --annotate position_label snp position gene upstream
downstream, --ucsc-build-version 38) and checks the rsID and gene of each key variant.
Exits non-zero on any mismatch.
"""
import csv
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
bf_dir, db, work = sys.argv[1], os.path.abspath(sys.argv[2]), os.path.abspath(sys.argv[3])

# (variant ID as in the core fixture .bim, expected rsID, expected gene). Biofilter reports a
# gene only for positions it maps to an rsID, so every key variant needs one.
KEY = [
    ("chr1:55039974:G:T", "rs11591147", "PCSK9"),      # PCSK9 R46L
    ("chr2:21009323:G:A", "rs693", "APOB"),            # APOB T2515T, GWAS lipids
    ("chr10:112998590:C:T", "rs7903146", "TCF7L2"),    # T2D
    ("chr19:11116926:C:T", "rs688", "LDLR"),           # LDLR N591N, GWAS LDL-C
    ("chr19:44908684:T:C", "rs429358", "APOE"),        # APOE e4
    ("chr19:44908822:C:T", "rs7412", "APOE"),          # APOE e2
    ("chr22:36265988:T:G", "rs60910145", "APOL1"),     # APOL1 G1 (I384M; rs73885319 is dbSNP-suspect)
    ("chr22:43928847:C:G", "rs738409", "PNPLA3"),      # PNPLA3 I148M
]

os.makedirs(work, exist_ok=True)
pos_file = os.path.join(work, "positions.txt")
with open(pos_file, "w") as fh:
    for vid, _, _ in KEY:
        chrom, pos = vid.split(":")[:2]
        fh.write("%s %s %s\n" % (chrom, vid, pos))

prefix = os.path.join(work, "check")
cmd = [sys.executable, "-I", os.path.join(HERE, "run_loki.py"), bf_dir, os.path.join(bf_dir, "biofilter.py"),
       "--knowledge", db, "--position-file", pos_file,
       "--annotate", "position_label", "snp", "position", "gene", "upstream", "downstream",
       "--report-invalid-input", "--overwrite", "--prefix", prefix, "--ucsc-build-version", "38",
       "--verbose"]
res = subprocess.run(cmd, cwd=work, capture_output=True, text=True)
if res.returncode != 0:
    sys.stderr.write(res.stdout + res.stderr)
    sys.exit("biofilter.py failed")
out = prefix + ".position_label.snp-position-gene-upstream-downstream"
rows = {}
with open(out) as fh:
    rd = csv.reader(fh, delimiter="\t")
    header = next(rd)
    header[0] = header[0].lstrip("#")
    for r in rd:
        rows.setdefault(r[0], []).append(dict(zip(header, r)))

bad = 0
print("check_db: variant\tsnp\tgene\tupstream\tdownstream")
for vid, rs, gene in KEY:
    got = rows.get(vid, [])
    snps = sorted({g["snp"] for g in got})
    genes = sorted({g["gene"] for g in got})
    ok = bool(got) and gene in genes and (rs is None or rs in snps)
    first = got[0] if got else {}
    print("check_db: %s\t%s\t%s\t%s\t%s\t%s" % (vid, ",".join(snps), ",".join(genes),
          first.get("upstream", ""), first.get("downstream", ""), "OK" if ok else "FAIL"))
    bad += not ok
if bad:
    sys.exit("check_db: %d key variant(s) not annotated as expected" % bad)
print("check_db: all %d key variants annotated" % len(KEY))
