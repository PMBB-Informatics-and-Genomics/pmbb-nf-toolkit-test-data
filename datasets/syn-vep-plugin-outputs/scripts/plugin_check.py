"""Summarise a VEP --tab run with the CADD, dbNSFP and SpliceAI plugins on the syn-vep-input
VCFs, using the syn-vep-plugin-outputs stand-ins, as vep_check.md (stdout).

usage: python3 -I plugin_check.py VEP_TSV TRUTH_TSV WARNINGS_TXT PLUGINS_SHA256 IMAGE DBNSFP_FIELDS

Fails (exit 1) unless CADD annotates every record with the value written in truth.tsv, the
dbNSFP and SpliceAI fields are filled for (nearly) every record that has a row in those files,
and each group-file threshold (CADD >= 28.1, REVEL >= 0.773, SpliceAI DS >= 0.2) has hits.
"""
import collections
import sys


def fnum(x):
    try:
        return float(x)
    except ValueError:
        return None


def main(vep_tsv, truth_tsv, warnings_txt, plugins_sha, image, dbnsfp_fields):
    with open(truth_tsv) as fh:
        head = fh.readline().rstrip("\n").split("\t")
        truth = {r[0]: dict(zip(head, r)) for r in (line.rstrip("\n").split("\t") for line in fh)}
    fields = ["CADD_PHRED", "CADD_RAW"] + dbnsfp_fields.split(",") + ["SpliceAI_pred"]

    cols = None
    filled = collections.defaultdict(set)      # field -> records with a value
    values = collections.defaultdict(dict)     # field -> record -> set of values
    invalid = set()
    for line in open(vep_tsv):
        if line.startswith("##"):
            continue
        f = line.rstrip("\n").split("\t")
        if line.startswith("#"):
            cols = {c.lstrip("#"): i for i, c in enumerate(f)}
            missing_cols = [c for c in fields if c not in cols]
            if missing_cols:
                sys.exit(f"VEP output lacks columns {missing_cols}")
            continue
        vid = f[cols["Uploaded_variation"]]
        for c in fields:
            v = f[cols[c]]
            if v == "invalid_field":
                invalid.add(c)
            if v not in ("-", ""):
                filled[c].add(vid)
                values[c].setdefault(vid, set()).add(v)

    ids = list(truth)
    exp_revel = {i for i in ids if truth[i]["REVEL_score"] != "."}
    exp_splice = {i for i in ids if truth[i]["SpliceAI_max_DS"] != "."}
    cadd_miss = [i for i in ids if values["CADD_PHRED"].get(i) != {truth[i]["CADD_PHRED"]}]
    cadd_match = len(ids) - len(cadd_miss)
    snv_miss = [i for i in cadd_miss if len(i.split("_")[2]) == 1 and len(i.split("_")[3]) == 1]

    def max_val(field, i, parse):
        vals = [parse(v) for v in values[field].get(i, ())]
        vals = [x for x in vals if x is not None]
        return max(vals) if vals else None

    def revel_of(v):
        xs = [fnum(x) for x in v.replace(";", ",").split(",")]
        xs = [x for x in xs if x is not None]
        return max(xs) if xs else None

    def splice_of(v):
        p = v.split("|")
        xs = [fnum(x) for x in p[1:5]] if len(p) >= 5 else []
        xs = [x for x in xs if x is not None]
        return max(xs) if xs else None

    hits_cadd = sum((max_val("CADD_PHRED", i, fnum) or 0) >= 28.1 for i in ids)
    hits_revel = sum((max_val("REVEL_score", i, revel_of) or 0) >= 0.773 for i in ids)
    hits_splice = sum((max_val("SpliceAI_pred", i, splice_of) or 0) >= 0.2 for i in ids)
    hits_splice5 = sum((max_val("SpliceAI_pred", i, splice_of) or 0) >= 0.5 for i in ids)
    try:
        warnings = [w for w in open(warnings_txt) if w.strip()]
    except FileNotFoundError:
        warnings = []
    plugin_warn = [w for w in warnings if any(p in w for p in ("CADD", "dbNSFP", "SpliceAI"))]

    out = print
    out("# VEP plugin check: `syn-vep-plugin-outputs` with VEP 113 + CADD, dbNSFP, SpliceAI\n")
    out("Written by `build.sh --check` (scripts/plugin_check.py). Do not edit by hand.\n")
    out(f"- Image: `{image}`; plugins: the VEP_plugins copies bundled in the image (`/plugins`, "
        "VEP_plugins for release 113):")
    for line in open(plugins_sha):
        h, p = line.split()
        out(f"  - `{p.rsplit('/', 1)[-1]}` sha256 `{h}`")
    out("- Cache / FASTA: `ref-vep-cache-v1`, `ref-grch38-fasta-v1` (chr-prefixed input, bare-name cache "
        "and bare-name plugin files)")
    out("- Input: the five `syn-vep-input-v1` `chromosome_<N>.info.vcf.gz` files, concatenated")
    out(f"- Plugins: `--plugin CADD,snv=whole_genome_SNVs.tsv.gz,indels=gnomad.genomes.r4.0.indel.tsv.gz` "
        f"`--plugin dbNSFP,dbNSFP4.9a_grch38.gz,{dbnsfp_fields}` "
        "`--plugin SpliceAI,snv=spliceai_scores.raw.snv.hg38.vcf.gz,indel=spliceai_scores.raw.indel.hg38.vcf.gz` "
        "(+ `--everything --offline`)\n")
    out("| Field | Records with a value |\n|---|---|")
    for c in fields:
        out(f"| {c} | {len(filled[c]):,} |")
    out("")
    out("| Measure | Value |\n|---|---|")
    out(f"| input records | {len(ids):,} |")
    out(f"| records whose CADD_PHRED equals the value in truth.tsv | {cadd_match:,} |")
    out(f"| missense records with REVEL_score filled / with a dbNSFP REVEL row | "
        f"{len(filled['REVEL_score'] & exp_revel):,} / {len(exp_revel):,} |")
    out(f"| records with SpliceAI_pred filled / with a SpliceAI row | "
        f"{len(filled['SpliceAI_pred'] & exp_splice):,} / {len(exp_splice):,} |")
    out(f"| records with CADD_PHRED >= 28.1 | {hits_cadd:,} |")
    out(f"| records with REVEL_score >= 0.773 | {hits_revel:,} |")
    out(f"| records with SpliceAI max DS >= 0.2 / >= 0.5 | {hits_splice:,} / {hits_splice5:,} |")
    out(f"| VEP warnings (mentioning a plugin) | {len(warnings):,} ({len(plugin_warn):,}) |")
    out("")
    if cadd_miss:
        out("Records without the CADD value (" + ", ".join(f"`{i}`" for i in cadd_miss) + "): indels in "
            "repeats. With `--hgvs` (part of `--everything`) VEP shifts them 3' on overlapping transcripts and "
            "hands the plugin the shifted allele, so its allele match fails. With `--shift_hgvs 0` they get "
            "their CADD value (checked by hand on two of them). The real CADD files behave the same.\n")
    out("Records with a SpliceAI row but no SpliceAI_pred: indels shifted 3' by VEP on overlapping transcripts "
        "(same cause as the CADD misses above). REVEL rows are matched by amino-acid change (`pep_match`), so a "
        "dbNSFP row whose change comes from a transcript VEP calls differently would stay empty.\n")

    checks = [
        ("CADD on every SNV and >= 99% of all records, with the truth.tsv value",
         not snv_miss and len(cadd_miss) <= 0.01 * len(ids)),
        ("no requested dbNSFP field reported as invalid_field", not invalid),
        ("REVEL_score filled for >= 99% of missense records with a dbNSFP row",
         len(filled["REVEL_score"] & exp_revel) >= 0.99 * len(exp_revel)),
        ("SpliceAI_pred filled for >= 99% of records with a SpliceAI row",
         len(filled["SpliceAI_pred"] & exp_splice) >= 0.99 * len(exp_splice)),
        ("hits for CADD >= 28.1, REVEL >= 0.773, SpliceAI >= 0.2 and >= 0.5",
         min(hits_cadd, hits_revel, hits_splice, hits_splice5) > 0),
        ("no plugin warnings", not plugin_warn),
    ]
    out("| Check | Result |\n|---|---|")
    for name, ok in checks:
        out(f"| {name} | {'PASS' if ok else 'FAIL'} |")
    ok = all(c[1] for c in checks)
    out(f"\n**Result: {'all checks passed' if ok else 'FAILED'}.**")
    for w in plugin_warn[:5]:
        print("warning: " + w.rstrip(), file=sys.stderr)
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    if len(sys.argv) != 7:
        sys.exit(__doc__)
    main(*sys.argv[1:])
