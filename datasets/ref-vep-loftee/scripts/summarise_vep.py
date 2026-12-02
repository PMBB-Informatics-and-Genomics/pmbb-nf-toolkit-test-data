#!/usr/bin/env python3
"""Summarise a VEP --tab output made by check_vep.sh and check LOFTEE really used each file.

usage: summarise_vep.py <vep.tsv> <n input variants> <annotation source> <image digest> <loftee commit>
Prints markdown to stdout; exits 1 if a check fails.
"""
import collections
import sys


def main() -> None:
    path, n_in, source, image, commit = sys.argv[1:6]
    header, rows = None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith("##"):
                continue
            f = line.rstrip("\n").split("\t")
            if line.startswith("#"):
                header = [h.lstrip("#") for h in f]
                continue
            rows.append(dict(zip(header, f)))

    variants = {r["Uploaded_variation"] for r in rows}
    tx_rows = [r for r in rows if r["Feature"] not in ("-", "")]
    lof = [r for r in rows if r["LoF"] in ("HC", "LC")]
    lof_var = {r["Uploaded_variation"] for r in lof}
    conf = collections.Counter(r["LoF"] for r in lof)
    filters, flags, info_keys = collections.Counter(), collections.Counter(), collections.Counter()
    gerp_nonzero = gerp_rows = 0
    for r in lof:
        for x in r["LoF_filter"].split(","):
            if x not in ("-", ""):
                filters[x] += 1
        for x in r["LoF_flags"].split(","):
            if x not in ("-", ""):
                flags[x] += 1
        for x in r["LoF_info"].split(","):
            if x in ("-", ""):
                continue
            k, _, v = x.partition(":")
            info_keys[k] += 1
            if k == "GERP_DIST":
                gerp_rows += 1
                gerp_nonzero += float(v) != 0.0
    snv = [r for r in rows if r["Feature"] not in ("-", "") and len(r["Allele"]) == 1
           and r["Allele"] != "-"]
    anc_ok = sum(1 for r in snv if r.get("ancestral", "-") not in ("-", "", "N"))

    checks = [
        ("every input variant annotated", len(variants) == int(n_in)),
        ("transcript-level rows present", len(tx_rows) > 0),
        ("LOFTEE HC calls present", conf["HC"] > 0),
        ("LOFTEE LC calls present", conf["LC"] > 0),
        ("GERP bigWig read (GERP_DIST != 0)", gerp_nonzero > 0),
        ("PhyloCSF db read (ANN_ORF present)", info_keys["ANN_ORF"] > 0),
        ("ancestral FASTA read (ancestral allele found)", anc_ok > 0),
    ]
    out = [
        "# VEP 113 + LOFTEE check: `ref-vep-loftee`",
        "",
        "Written by `check_vep.sh` (not part of the release). VEP run offline in docker.",
        "",
        f"- VEP image: `{image}`",
        f"- LOFTEE commit: `{commit}` (grch38 branch), loaded from the release's plugin tarball",
        f"- Annotation source: {source}; FASTA: panel GRCh38 FASTA (`ref-grch38-fasta`)",
        "- Input: core genotype fixture variants (`core-1kg-hg38-panel-geno`, chr-prefixed) within "
        "10 bp of a protein-coding CDS in R1-R7",
        "",
        "| Measure | Value |",
        "|---|---|",
        f"| input variants | {n_in} |",
        f"| variants in output | {len(variants)} |",
        f"| output rows (variant x feature) | {len(rows)} |",
        f"| rows with a LoF call | {len(lof)} (HC {conf['HC']}, LC {conf['LC']}) |",
        f"| variants with a LoF call | {len(lof_var)} |",
        f"| LoF rows with GERP_DIST / non-zero | {gerp_rows} / {gerp_nonzero} |",
        f"| transcript-level SNV rows with an ancestral allele | {anc_ok} of {len(snv)} |",
        f"| LoF_filter counts | {', '.join(f'{k} {v}' for k, v in sorted(filters.items())) or '-'} |",
        f"| LoF_flags counts | {', '.join(f'{k} {v}' for k, v in sorted(flags.items())) or '-'} |",
        f"| LoF_info keys | {', '.join(f'{k} {v}' for k, v in sorted(info_keys.items())) or '-'} |",
        "",
        "| Check | Result |",
        "|---|---|",
    ]
    out += [f"| {name} | {'PASS' if ok else 'FAIL'} |" for name, ok in checks]
    print("\n".join(out))
    if not all(ok for _, ok in checks):
        sys.exit(1)


if __name__ == "__main__":
    main()
