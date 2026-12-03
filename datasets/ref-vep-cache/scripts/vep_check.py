"""Check VEP --tab output made with the panel cache and print a markdown report.

Usage: python3 -I vep_check.py <vep.tsv> <input sites .vcf> <vep image> <fasta label or "-">
With "-" (VEP run without --fasta, so --hgvs is off) HGVSc/HGVSp are reported, not required.
Exits non-zero if a check fails (the report is still printed, with the failures listed).
"""
import collections
import sys

vep_tsv, vcf, image, fasta = sys.argv[1:5]

# input variants
inputs = []
with open(vcf) as fh:
    for line in fh:
        if not line.startswith("#"):
            inputs.append(line.split("\t", 3)[2])

header, rows = None, []
with open(vep_tsv) as fh:
    for line in fh:
        if line.startswith("##"):
            continue
        f = line.rstrip("\n").split("\t")
        if line.startswith("#"):
            header = [h.lstrip("#") for h in f]
            continue
        rows.append(dict(zip(header, f)))

failures = []


def check(ok, msg):
    if not ok:
        failures.append(msg)
    return ok


ids_out = {r["Uploaded_variation"] for r in rows}
check(set(inputs) == ids_out, f"variants in output {len(ids_out)} != input {len(inputs)}")

tx_rows = [r for r in rows if r.get("Feature", "-").startswith("ENST")]
check(len(tx_rows) > 0.5 * len(rows), "fewer than half the rows are on Ensembl transcripts")
vars_with_tx = {r["Uploaded_variation"] for r in tx_rows}

# columns that must be populated somewhere (not all '-')
must_have = ["Consequence", "IMPACT", "SYMBOL", "Gene", "Feature", "BIOTYPE", "CANONICAL",
             "MANE_SELECT", "SIFT", "PolyPhen", "DOMAINS", "HGVSc", "HGVSp", "Existing_variation",
             "AF", "AFR_AF", "gnomADe_AF", "gnomADg_AF", "MAX_AF", "CLIN_SIG", "SOMATIC", "PHENO",
             "PUBMED", "MOTIF_NAME", "TSL", "APPRIS", "CCDS", "ENSP", "SWISSPROT", "UNIPARC"]
filled = {}
for col in must_have:
    n = sum(1 for r in rows if r.get(col, "-") not in ("-", ""))
    filled[col] = n
    if col in ("MOTIF_NAME", "SOMATIC") or (fasta == "-" and col in ("HGVSc", "HGVSp")):
        continue  # reported, not required
    check(col in header and n > 0, f"column {col} empty or missing")

# consequences on any feature, per variant: the most severe term VEP reports first per row
csq = collections.Counter()
for r in rows:
    for term in r["Consequence"].split(","):
        csq[term] += 1
for term in ["missense_variant", "synonymous_variant", "stop_gained", "frameshift_variant",
             "splice_donor_variant", "splice_acceptor_variant", "intron_variant",
             "3_prime_UTR_variant", "5_prime_UTR_variant", "inframe_deletion",
             "regulatory_region_variant", "upstream_gene_variant", "intergenic_variant"]:
    check(csq[term] > 0, f"no {term} in output")

# key variants on their MANE Select transcript
key = [
    ("chr1:55039974:G:T", "PCSK9", "missense_variant", "PCSK9 R46L"),
    ("chr1:55063542:C:A", "PCSK9", "stop_gained", "PCSK9 C679X"),
    ("chr10:112998590:C:T", "TCF7L2", "intron_variant", "TCF7L2 rs7903146"),
    ("chr19:44908684:T:C", "APOE", "missense_variant", "APOE rs429358"),
    ("chr19:44908822:C:T", "APOE", "missense_variant", "APOE rs7412"),
    ("chr22:36265860:A:G", "APOL1", "missense_variant", "APOL1 G1 (S342G)"),
    ("chr22:36265988:T:G", "APOL1", "missense_variant", "APOL1 G1 (I384M)"),
    ("chr22:36265995:AATAATT:A", "APOL1", "inframe_deletion", "APOL1 G2"),
    ("chr22:43928847:C:G", "PNPLA3", "missense_variant", "PNPLA3 I148M"),
]
key_lines = []
for vid, gene, want, label in key:
    hits = [r for r in rows if r["Uploaded_variation"] == vid and r.get("SYMBOL") == gene
            and r.get("MANE_SELECT", "-") != "-"]
    if not check(bool(hits), f"{label} ({vid}): no {gene} MANE Select row"):
        key_lines.append(f"| {label} | `{vid}` | MISSING | | | | | |")
        continue
    r = hits[0]
    check(want in r["Consequence"].split(","), f"{label}: expected {want}, got {r['Consequence']}")
    rsids = ",".join(x for x in r.get("Existing_variation", "-").split(",") if x.startswith("rs")) or "-"
    key_lines.append(
        f"| {label} | `{vid}` | {r['Feature']} ({r['MANE_SELECT']}) | {r['Consequence']} | "
        f"{r.get('HGVSp', '-')} | {rsids} | {r.get('gnomADg_AF', '-')} | {r.get('CLIN_SIG', '-')} |")

print("# VEP check: `ref-vep-cache` with VEP 113 --offline")
print()
print("Written by `build.sh --check` (scripts/vep_check.py). Do not edit by hand.")
print()
print(f"- Image: `{image}`")
fasta_opt = "" if fasta == "-" else " --fasta <fasta>"
print("- Command: `vep --offline --cache --dir_cache <cache> --species homo_sapiens --assembly GRCh38 "
      f"--cache_version 113 --everything --fork 4 --no_stats --tab{fasta_opt}`")
print(f"- FASTA: {'none (HGVS off; HGVSc/HGVSp not required)' if fasta == '-' else '`' + fasta + '`'}")
print("- Input: sites of `core_1kg_hg38_panel.vcf.gz` (release `core-1kg-hg38-panel-geno-v1`) "
      "inside regions R1-R7")
print(f"- Variants in: {len(inputs):,}; variants out: {len(ids_out):,}; output rows: {len(rows):,}; "
      f"rows on Ensembl transcripts: {len(tx_rows):,}; variants with ≥ 1 transcript row: {len(vars_with_tx):,}")
print()
print("## Key variants (MANE Select transcript)")
print()
print("| Variant | ID | Transcript | Consequence | HGVSp | rsID | gnomADg_AF | CLIN_SIG |")
print("|---|---|---|---|---|---|---|---|")
print("\n".join(key_lines))
print()
print("## Rows with a value, per column")
print()
print("| Column | Rows |")
print("|---|---|")
for col in must_have:
    print(f"| {col} | {filled[col]:,} |")
print()
print("## Consequence terms (rows containing the term)")
print()
print("| Term | Rows |")
print("|---|---|")
for term, n in sorted(csq.items(), key=lambda x: (-x[1], x[0])):
    print(f"| {term} | {n:,} |")
print()
if failures:
    print("## FAILED")
    print()
    for f in failures:
        print(f"- {f}")
    sys.exit(1)
print("**Result: all checks passed.**")
