"""Write synthetic CADD, dbNSFP and SpliceAI stand-in tables (FABRICATED scores) for the
syn-vep-input variants, in the layouts the VEP 113 plugins read.

usage: python3 -I make_plugin_files.py VARIANTS_TSV CSQ_TSV GFF3 SEED OUT_DIR

  VARIANTS_TSV  syn-vep-input variants.tsv
  CSQ_TSV       chrom pos ref alt BCSQ from `bcftools csq -l` on every SNV position x 3 ALTs plus
                every indel of VARIANTS_TSV (chr-prefixed, Ensembl 113 GFF3)
  GFF3          the same chr-prefixed Ensembl 113 GFF3 (gene/transcript/CDS rows)
  SEED          string; every score is a function of (SEED, variant, field) only (sha256-based),
                so a variant's scores don't depend on which other variants are in the set

Writes (uncompressed; build.sh bgzips and indexes them), chromosome names bare (1, 22) as in
the real files:
  whole_genome_SNVs.tsv, gnomad.genomes.r4.0.indel.tsv   CADD v1.7 layout
  dbNSFP4.9a_grch38                                       dbNSFP 4.x layout (column subset)
  spliceai_scores.raw.snv.hg38.vcf, spliceai_scores.raw.indel.hg38.vcf   SpliceAI v1.3 layout
  truth.tsv   per syn-vep-input record: consequence class and the scores written for it
"""
import hashlib
import re
import sys

LOF = {"stop_gained", "frameshift", "splice_acceptor", "splice_donor", "start_lost", "stop_lost"}
MISSENSE = {"missense", "inframe_insertion", "inframe_deletion", "inframe_altering"}
DBNSFP_TERMS = {"missense", "stop_gained", "stop_lost", "start_lost"}  # plugin's default filter
CHROM_ORDER = {"1": 1, "2": 2, "10": 10, "19": 19, "22": 22}
CONTIG_LEN = {"1": 248956422, "2": 242193529, "10": 133797422, "19": 58617616, "22": 50818468}

# CADD: (RawScore, PHRED) knots; PHRED is a monotonic piecewise-linear function of RawScore
PHRED_KNOTS = [(-2.0, 0.0), (0.0, 2.0), (1.0, 8.0), (2.0, 17.0), (3.0, 22.5), (4.0, 26.0),
               (5.0, 29.0), (6.0, 32.0), (8.0, 38.0), (10.0, 50.0)]
# (low, high) RawScore range per consequence class
CADD_RANGE = {"lof": (5.5, 9.0), "missense": (1.0, 5.5), "splice_region": (0.5, 3.0),
              "synonymous": (-0.5, 1.5), "utr": (-0.5, 1.5), "noncoding": (-1.5, 1.0),
              "intergenic": (-2.0, 0.5)}

DBNSFP_COLS = ["#chr", "pos(1-based)", "ref", "alt", "aaref", "aaalt", "rs_dbSNP", "aapos",
               "genename", "Ensembl_geneid", "Ensembl_transcriptid", "Ensembl_proteinid",
               "Uniprot_acc", "Uniprot_entry", "VEP_canonical", "SIFT_score", "SIFT_pred",
               "Polyphen2_HDIV_score", "Polyphen2_HDIV_pred", "Polyphen2_HVAR_score",
               "Polyphen2_HVAR_pred", "LRT_score", "LRT_pred", "MutationTaster_score",
               "MutationTaster_pred", "REVEL_score", "AlphaMissense_score", "AlphaMissense_pred",
               "CADD_raw", "CADD_phred"]

DBNSFP_DESC = {
    "#chr": "chromosome number (bare name)", "pos(1-based)": "position on GRCh38 (1-based)",
    "ref": "reference nucleotide allele (+ strand)", "alt": "alternative nucleotide allele (+ strand)",
    "aaref": "reference amino acid (X = stop)", "aaalt": "alternative amino acid (X = stop)",
    "rs_dbSNP": "rs number (always . in the stand-in)",
    "aapos": "amino acid position; one entry per Ensembl_transcriptid, separated by ;",
    "genename": "Ensembl 113 gene name, per transcript", "Ensembl_geneid": "Ensembl 113 gene ID, per transcript",
    "Ensembl_transcriptid": "Ensembl 113 transcript IDs with this amino acid change, separated by ;",
    "Ensembl_proteinid": "Ensembl 113 protein ID, per transcript",
    "Uniprot_acc": "UniProt accession (always . in the stand-in)", "Uniprot_entry": "UniProt entry (always . in the stand-in)",
    "VEP_canonical": "YES if the transcript is Ensembl canonical, per transcript",
    "SIFT_score": "FABRICATED SIFT-like score in [0,1], per transcript", "SIFT_pred": "D if SIFT_score < 0.05, else T",
    "Polyphen2_HDIV_score": "FABRICATED PolyPhen-2 HDIV-like score", "Polyphen2_HDIV_pred": "D >= 0.957, P >= 0.454, else B",
    "Polyphen2_HVAR_score": "FABRICATED PolyPhen-2 HVAR-like score", "Polyphen2_HVAR_pred": "D >= 0.909, P >= 0.447, else B",
    "LRT_score": "FABRICATED LRT-like score", "LRT_pred": "D or N",
    "MutationTaster_score": "FABRICATED MutationTaster-like score", "MutationTaster_pred": "A, D or N",
    "REVEL_score": "FABRICATED REVEL-like score in [0,1], per transcript",
    "AlphaMissense_score": "FABRICATED AlphaMissense-like score", "AlphaMissense_pred": "P >= 0.564, B < 0.34, else A",
    "CADD_raw": "FABRICATED, same value as the stand-in CADD file", "CADD_phred": "FABRICATED, same value as the stand-in CADD file",
}

SPLICEAI_INFO = ('##INFO=<ID=SpliceAI,Number=.,Type=String,Description="SpliceAIv1.3 variant annotation. '
                 'These include delta scores (DS) and delta positions (DP) for acceptor gain (AG), acceptor '
                 'loss (AL), donor gain (DG), and donor loss (DL). Format: '
                 'ALLELE|SYMBOL|DS_AG|DS_AL|DS_DG|DS_DL|DP_AG|DP_AL|DP_DG|DP_DL">')
NOTE = "SYNTHETIC stand-in with FABRICATED scores (pmbb-nf-toolkit-test-data syn-vep-plugin-outputs); not real data"

SEED = ""


def u(*key):
    """Uniform [0, 1) from sha256(SEED|key...)."""
    h = hashlib.sha256("|".join([SEED, *map(str, key)]).encode()).digest()
    return int.from_bytes(h[:8], "big") / 2.0 ** 64


def clamp(x, lo=0.0, hi=1.0):
    return min(hi, max(lo, x))


def phred(raw):
    for (x0, y0), (x1, y1) in zip(PHRED_KNOTS, PHRED_KNOTS[1:]):
        if raw <= x1:
            return y0 + (max(raw, x0) - x0) * (y1 - y0) / (x1 - x0)
    return PHRED_KNOTS[-1][1]


def parse_attrs(s):
    return dict(kv.split("=", 1) for kv in s.split(";") if "=" in kv)


def read_gff(path):
    genes, tx, prot = {}, {}, {}
    with open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9:
                continue
            a = parse_attrs(f[8])
            ida = a.get("ID", "")
            if ida.startswith("gene:"):
                genes[ida[5:]] = a.get("Name", ".")
            elif ida.startswith("transcript:"):
                tx[ida[11:]] = (a.get("Parent", "")[5:], "Ensembl_canonical" in a.get("tag", "").split(","))
            elif f[2] == "CDS" and "protein_id" in a:
                prot[a.get("Parent", "")[11:]] = a["protein_id"]
    return genes, tx, prot


def csq_class(terms):
    """Most severe class over the consequence terms of one allele."""
    if not terms:
        return "intergenic"
    if terms & LOF:
        return "lof"
    if terms & MISSENSE:
        return "missense"
    if "splice_region" in terms:
        return "splice_region"
    if "synonymous" in terms:
        return "synonymous"
    if terms & {"3_prime_utr", "5_prime_utr"}:
        return "utr"
    return "noncoding"


def cadd_raw(key, cls, plp):
    lo, hi = CADD_RANGE[cls]
    raw = lo + (hi - lo) * u(key, "cadd")
    if plp:  # ClinVar P/LP records: high CADD
        raw = max(raw, 4.0 + 4.5 * u(key, "cadd_plp"))
    return raw


def main(variants_tsv, csq_tsv, gff3, seed, out):
    global SEED
    SEED = seed
    genes, tx, prot = read_gff(gff3)

    with open(variants_tsv) as fh:
        head = fh.readline().rstrip("\n").split("\t")
        variants = [dict(zip(head, line.rstrip("\n").split("\t"))) for line in fh]
    plp = {(v["chrom"][3:], int(v["pos"]), v["ref"], v["alt"]) for v in variants if v["clinvar_plp"] == "y"}

    # consequences per allele: terms, and per gene name the terms (for SpliceAI)
    alleles = {}  # (chrom, pos, ref, alt) -> list of (terms set, gene name, transcript, aa)
    with open(csq_tsv) as fh:
        for line in fh:
            c, p, r, a, bcsq = line.rstrip("\n").split("\t")
            entries = []
            if bcsq not in (".", ""):
                for e in bcsq.split(","):
                    f = e.split("|")
                    if len(f) < 3 or f[0].startswith("@"):
                        continue
                    entries.append((set(f[0].split("&")), f[1], f[2], f[5] if len(f) > 5 else ""))
            alleles[(c[3:], int(p), r, a)] = entries

    def sort_key(k):
        return (CHROM_ORDER[k[0]], k[1], k[2], k[3])

    snv_keys = sorted((k for k in alleles if len(k[2]) == 1 and len(k[3]) == 1), key=sort_key)
    indel_keys = sorted((k for k in alleles if not (len(k[2]) == 1 and len(k[3]) == 1)), key=sort_key)
    scores = {}  # key -> dict for truth.tsv

    # ---- CADD -------------------------------------------------------------------------------
    cadd_head = (f"## CADD GRCh38-v1.7 file layout. {NOTE}\n"
                 "#Chrom\tPos\tRef\tAlt\tRawScore\tPHRED\n")
    for name, keys in (("whole_genome_SNVs.tsv", snv_keys), ("gnomad.genomes.r4.0.indel.tsv", indel_keys)):
        with open(f"{out}/{name}", "w") as fh:
            fh.write(cadd_head)
            for k in keys:
                terms = set().union(*(e[0] for e in alleles[k])) if alleles[k] else set()
                cls = csq_class(terms)
                raw = cadd_raw(k, cls, k in plp)
                ph = phred(raw)
                scores[k] = {"class": cls, "CADD_RAW": f"{raw:.6f}", "CADD_PHRED": f"{ph:.3f}"}
                fh.write(f"{k[0]}\t{k[1]}\t{k[2]}\t{k[3]}\t{raw:.6f}\t{ph:.3f}\n")

    # ---- dbNSFP: one row per SNV allele x distinct (aaref, aaalt) -----------------------------
    aa_re = re.compile(r"^(\d+)([A-Z*])>(\d+)([A-Z*])$")
    with open(f"{out}/dbNSFP4.9a_grch38", "w") as fh:
        fh.write("\t".join(DBNSFP_COLS) + "\n")
        for k in snv_keys:
            groups = {}
            for terms, gname, tid, aa in alleles[k]:
                if not terms & DBNSFP_TERMS or tid not in tx:
                    continue
                m = aa_re.match(aa)
                if not m:
                    continue
                aaref, aaalt = m.group(2).replace("*", "X"), m.group(4).replace("*", "X")
                groups.setdefault((aaref, aaalt), []).append((tid, int(m.group(1)), terms))
            for (aaref, aaalt), txs in sorted(groups.items()):
                txs.sort()
                missense = aaref != "X" and aaalt != "X"
                vk = (*k, aaref, aaalt)
                if missense:
                    revel = 0.03 + 0.62 * u(vk, "revel") ** 1.5
                    if u(vk, "revel_hi") < 0.15:
                        revel = 0.773 + 0.22 * u(vk, "revel_hi_v")
                    if k in plp:
                        revel = 0.80 + 0.19 * u(vk, "revel_plp")
                    sift = clamp((1 - revel) ** 2 * (0.05 + 0.95 * u(vk, "sift")))
                    hdiv = clamp(revel + 0.3 * (u(vk, "hdiv") - 0.4))
                    hvar = clamp(hdiv - 0.08 * u(vk, "hvar"))
                    lrt = (1 - revel) ** 4 * u(vk, "lrt")
                    mt = clamp(0.25 + 0.75 * revel + 0.1 * (u(vk, "mt") - 0.5))
                    am = clamp(revel + 0.3 * (u(vk, "am") - 0.5))
                    row_scores = {
                        "SIFT_score": f"{sift:.3f}", "SIFT_pred": "D" if sift < 0.05 else "T",
                        "Polyphen2_HDIV_score": f"{hdiv:.3f}",
                        "Polyphen2_HDIV_pred": "D" if hdiv >= 0.957 else "P" if hdiv >= 0.454 else "B",
                        "Polyphen2_HVAR_score": f"{hvar:.3f}",
                        "Polyphen2_HVAR_pred": "D" if hvar >= 0.909 else "P" if hvar >= 0.447 else "B",
                        "LRT_score": f"{lrt:.6f}", "LRT_pred": "D" if revel >= 0.6 else "N",
                        "MutationTaster_score": f"{mt:.3f}", "MutationTaster_pred": "D" if mt > 0.5 else "N",
                        "REVEL_score": f"{revel:.3f}", "AlphaMissense_score": f"{am:.4f}",
                        "AlphaMissense_pred": "P" if am >= 0.564 else "B" if am < 0.34 else "A",
                    }
                else:  # stop gained / lost: no missense predictors, as in dbNSFP
                    row_scores = {c: "." for c in DBNSFP_COLS[15:28]}
                    row_scores.update({"MutationTaster_score": "1", "MutationTaster_pred": "A",
                                       "LRT_score": f"{0.001 * u(vk, 'lrt'):.6f}", "LRT_pred": "D"})
                per_tx = {
                    "aapos": [str(t[1]) for t in txs],
                    "genename": [genes.get(tx[t[0]][0], ".") for t in txs],
                    "Ensembl_geneid": [tx[t[0]][0] for t in txs],
                    "Ensembl_transcriptid": [t[0] for t in txs],
                    "Ensembl_proteinid": [prot.get(t[0], ".") for t in txs],
                    "VEP_canonical": ["YES" if tx[t[0]][1] else "." for t in txs],
                    "SIFT_score": [row_scores["SIFT_score"]] * len(txs),
                    "SIFT_pred": [row_scores["SIFT_pred"]] * len(txs),
                    "REVEL_score": [row_scores["REVEL_score"]] * len(txs),
                }
                vals = {"#chr": k[0], "pos(1-based)": str(k[1]), "ref": k[2], "alt": k[3],
                        "aaref": aaref, "aaalt": aaalt, "rs_dbSNP": ".", "Uniprot_acc": ".",
                        "Uniprot_entry": ".", "CADD_raw": scores[k]["CADD_RAW"],
                        "CADD_phred": scores[k]["CADD_PHRED"]}
                vals.update(row_scores)
                vals.update({c: "." if set(v) == {"."} else ";".join(v) for c, v in per_tx.items()})
                fh.write("\t".join(vals[c] for c in DBNSFP_COLS) + "\n")
                if missense:
                    prev = scores[k].get("REVEL_score")
                    if prev is None or float(row_scores["REVEL_score"]) > float(prev):
                        scores[k]["REVEL_score"] = row_scores["REVEL_score"]

    # readme in the dbNSFP layout (`<n>\t<column>: <description>`); the VEP plugin reads column
    # descriptions from a file matching /dbnsfp.*readme\.txt/i next to the data file
    with open(f"{out}/dbNSFP4.9a.readme.txt", "w") as fh:
        fh.write(f"dbNSFP 4.9a layout, column subset. {NOTE}\n\nColumns:\n")
        for n, c in enumerate(DBNSFP_COLS, 1):
            fh.write(f"{n}\t{c.lstrip('#')}: {DBNSFP_DESC[c]}\n")

    # ---- SpliceAI: one record per allele x overlapping gene (named) ---------------------------
    def spliceai_fields(k, gname, terms):
        key = (*k, gname)
        ds = {d: round(0.05 * u(key, d) ** 3, 2) for d in ("AG", "AL", "DG", "DL")}
        if terms & {"splice_acceptor", "splice_donor"}:
            loss = "AL" if "splice_acceptor" in terms else "DL"
            ds[loss] = round(0.5 + 0.49 * u(key, "loss"), 2)
        elif "splice_region" in terms:
            d = ("AL", "DL", "AG", "DG")[int(4 * u(key, "which"))]
            ds[d] = round(0.2 + 0.5 * u(key, "sr"), 2)
        elif u(key, "cryptic") < 0.03:  # occasional cryptic site gain anywhere in the gene
            d = "AG" if u(key, "which") < 0.5 else "DG"
            ds[d] = round(0.2 + 0.7 * u(key, "cg"), 2)
        dp = {d: int(101 * u(key, "dp" + d)) - 50 for d in ("AG", "AL", "DG", "DL")}
        return ds, dp

    vcf_head = ["##fileformat=VCFv4.2", f"##comment={NOTE}", "##reference=GRCh38/hg38"]
    vcf_head += [f"##contig=<ID={c},length={n}>" for c, n in CONTIG_LEN.items()]
    vcf_head += [SPLICEAI_INFO, "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"]
    for name, keys in (("spliceai_scores.raw.snv.hg38.vcf", snv_keys),
                       ("spliceai_scores.raw.indel.hg38.vcf", indel_keys)):
        with open(f"{out}/{name}", "w") as fh:
            fh.write("\n".join(vcf_head) + "\n")
            for k in keys:
                by_gene = {}
                for terms, gname, _, _ in alleles[k]:
                    # named genes only (csq falls back to the gene ID when a gene has no name;
                    # the SpliceAI plugin matches the row's SYMBOL to the transcript's gene symbol)
                    if gname and gname != "." and not re.match(r"^ENSG\d+$", gname):
                        by_gene.setdefault(gname, set()).update(terms)
                for gname in sorted(by_gene):
                    ds, dp = spliceai_fields(k, gname, by_gene[gname])
                    info = "|".join([k[3], gname] + [f"{ds[d]:.2f}" for d in ("AG", "AL", "DG", "DL")]
                                    + [str(dp[d]) for d in ("AG", "AL", "DG", "DL")])
                    fh.write(f"{k[0]}\t{k[1]}\t.\t{k[2]}\t{k[3]}\t.\t.\tSpliceAI={info}\n")
                    mx = max(ds.values())
                    if mx > float(scores[k].get("SpliceAI_max_DS", -1)):
                        scores[k]["SpliceAI_max_DS"] = f"{mx:.2f}"
                        scores[k]["SpliceAI_gene"] = gname

    # ---- truth.tsv: one row per syn-vep-input record ------------------------------------------
    with open(f"{out}/truth.tsv", "w") as fh:
        cols = ["CADD_RAW", "CADD_PHRED", "REVEL_score", "SpliceAI_max_DS", "SpliceAI_gene"]
        fh.write("variant_id\tcsq_class\t" + "\t".join(cols) + "\tcadd_ge_28.1\trevel_ge_0.773\tspliceai_ge_0.2\n")
        for v in variants:
            k = (v["chrom"][3:], int(v["pos"]), v["ref"], v["alt"])
            s = scores[k]
            vals = [s.get(c, ".") for c in cols]
            flags = ["y" if float(s["CADD_PHRED"]) >= 28.1 else "n",
                     "y" if s.get("REVEL_score") and float(s["REVEL_score"]) >= 0.773 else "n",
                     "y" if s.get("SpliceAI_max_DS") and float(s["SpliceAI_max_DS"]) >= 0.2 else "n"]
            fh.write("\t".join([v["variant_id"], s["class"]] + vals + flags) + "\n")


if __name__ == "__main__":
    if len(sys.argv) != 6:
        sys.exit(__doc__)
    main(*sys.argv[1:])
