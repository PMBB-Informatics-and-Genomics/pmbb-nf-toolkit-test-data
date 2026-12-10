"""Summarise a VEP --tab --everything run on the syn-vep-input VCFs as vep_check.md (stdout).

usage: python3 -I vep_check.py VEP_TSV VARIANTS_TSV WARNINGS_TXT IMAGE

Fails (exit 1) unless every input record is in the output, every record overlaps the cache
(no record without any annotation) and the key coding classes are present.
"""
import collections
import sys

KEY_TERMS = ["missense_variant", "synonymous_variant", "stop_gained", "frameshift_variant",
             "splice_acceptor_variant", "splice_donor_variant", "splice_region_variant",
             "inframe_insertion", "inframe_deletion", "start_lost", "stop_lost",
             "intron_variant", "3_prime_UTR_variant", "5_prime_UTR_variant",
             "upstream_gene_variant", "downstream_gene_variant", "intergenic_variant"]
CODING = {"missense_variant", "synonymous_variant", "stop_gained", "frameshift_variant",
          "inframe_insertion", "inframe_deletion", "start_lost", "stop_lost", "stop_retained_variant",
          "protein_altering_variant", "start_retained_variant", "coding_sequence_variant",
          "incomplete_terminal_codon_variant", "splice_acceptor_variant", "splice_donor_variant"}
LOF = {"stop_gained", "frameshift_variant", "splice_acceptor_variant", "splice_donor_variant",
       "start_lost"}


def main(vep_tsv, variants_tsv, warnings_txt, image):
    with open(variants_tsv) as fh:
        head = fh.readline().rstrip("\n").split("\t")
        variants = [dict(zip(head, line.rstrip("\n").split("\t"))) for line in fh]
    ids = [v["variant_id"] for v in variants]

    cols, rows = None, 0
    terms = collections.defaultdict(set)      # variant -> consequence terms
    tx = set()                                # variants with a transcript row
    mane_terms = {}                           # variant -> consequences on MANE Select
    for line in open(vep_tsv):
        if line.startswith("##"):
            continue
        f = line.rstrip("\n").split("\t")
        if line.startswith("#"):
            cols = {c.lstrip("#"): i for i, c in enumerate(f)}
            continue
        rows += 1
        vid = f[cols["Uploaded_variation"]]
        cons = f[cols["Consequence"]].split(",")
        terms[vid].update(cons)
        if f[cols["Feature_type"]] == "Transcript":
            tx.add(vid)
            if f[cols["MANE_SELECT"]] not in ("-", ""):
                mane_terms.setdefault(vid, set()).update(cons)

    missing = [i for i in ids if i not in terms]
    no_tx = [i for i in ids if i in terms and i not in tx]
    intergenic_only = [i for i in ids if terms.get(i) == {"intergenic_variant"}]
    try:
        warnings = [w.rstrip("\n") for w in open(warnings_txt)]
    except FileNotFoundError:  # VEP writes the file only when it warns
        warnings = []
    warn_kinds = collections.Counter(w.split(":")[0][:80] for w in warnings if w.strip())

    term_counts = collections.Counter(t for i in ids for t in terms.get(i, ()))
    out = print
    out("# VEP check: `syn-vep-input` with VEP 113 --offline --everything\n")
    out("Written by `build.sh --check` (scripts/vep_check.py). Do not edit by hand.\n")
    out(f"- Image: `{image}`")
    out("- Command: `vep --offline --cache --dir_cache <cache> --species homo_sapiens --assembly GRCh38 "
        "--cache_version 113 --everything --fork 4 --no_stats --tab --fasta <fasta>`")
    out("- Cache: `ref_vep_cache_113_GRCh38_panel.tar.gz` (release `ref-vep-cache-v1`); FASTA: "
        "`ref_grch38_panel.fa.gz` (release `ref-grch38-fasta-v1`)")
    out("- Input: the five `chromosome_<N>.info.vcf.gz` files concatenated; REF alleles checked against "
        "the FASTA first (`bcftools norm -c e`: no mismatch)\n")
    out("| Measure | Value |\n|---|---|")
    out(f"| input records | {len(ids):,} |")
    out(f"| records in VEP output | {len(ids) - len(missing):,} |")
    out(f"| output rows | {rows:,} |")
    out(f"| records with >= 1 transcript row | {len(tx & set(ids)):,} |")
    out(f"| records with only `intergenic_variant` | {len(intergenic_only):,} |")
    out(f"| records with a coding or splice-site consequence (any transcript) | "
        f"{sum(bool(terms.get(i, set()) & CODING) for i in ids):,} |")
    out(f"| records with a LoF consequence (stop_gained, frameshift, splice acceptor/donor, start_lost) | "
        f"{sum(bool(terms.get(i, set()) & LOF) for i in ids):,} |")
    out(f"| VEP warnings | {len(warnings):,} |")
    out("")

    out("## Records per consequence term (record counted once per term, any transcript)\n")
    out("| Term | Records | On MANE Select |\n|---|---|---|")
    mane_counts = collections.Counter(t for i in ids for t in mane_terms.get(i, ()))
    for t in KEY_TERMS:
        out(f"| {t} | {term_counts.get(t, 0):,} | {mane_counts.get(t, 0):,} |")
    others = sorted((t for t in term_counts if t not in KEY_TERMS), key=lambda t: (-term_counts[t], t))
    for t in others:
        out(f"| {t} | {term_counts[t]:,} | {mane_counts.get(t, 0):,} |")
    out("")

    out("## By selection class (`variants.tsv`)\n")
    out("| Source | Class | Type | Records | With transcript row | Coding/splice-site | LoF | Missense |")
    out("|---|---|---|---|---|---|---|---|")
    groups = collections.defaultdict(list)
    for v in variants:
        groups[(v["source"], v["class"], v["type"])].append(v["variant_id"])
    for key in sorted(groups):
        g = groups[key]
        out(f"| {key[0]} | {key[1]} | {key[2]} | {len(g):,} | {sum(i in tx for i in g):,} | "
            f"{sum(bool(terms.get(i, set()) & CODING) for i in g):,} | "
            f"{sum(bool(terms.get(i, set()) & LOF) for i in g):,} | "
            f"{sum('missense_variant' in terms.get(i, set()) for i in g):,} |")
    out("")

    if warn_kinds:
        out("## VEP warnings\n")
        out("| Warning (first 80 characters before ':') | Lines |\n|---|---|")
        for k, n in warn_kinds.most_common():
            out(f"| `{k}` | {n} |")
        out("")

    checks = [
        ("every input record in the output", not missing),
        ("every record has a transcript row or is intergenic (inside the cache bins)",
         all(i in tx or "intergenic_variant" in terms.get(i, set()) for i in ids)),
        ("missense_variant present", term_counts["missense_variant"] > 0),
        ("stop_gained present", term_counts["stop_gained"] > 0),
        ("frameshift_variant present", term_counts["frameshift_variant"] > 0),
        ("splice_acceptor/donor present",
         term_counts["splice_acceptor_variant"] + term_counts["splice_donor_variant"] > 0),
        ("synonymous_variant present", term_counts["synonymous_variant"] > 0),
    ]
    out("| Check | Result |\n|---|---|")
    for name, ok in checks:
        out(f"| {name} | {'PASS' if ok else 'FAIL'} |")
    ok = all(c[1] for c in checks)
    out(f"\n**Result: {'all checks passed' if ok else 'FAILED'}.**")
    if missing:
        print(f"missing from VEP output: {missing[:10]}", file=sys.stderr)
    if no_tx:
        print(f"note: {len(no_tx)} records without a transcript row", file=sys.stderr)
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    if len(sys.argv) != 5:
        sys.exit(__doc__)
    main(*sys.argv[1:])
