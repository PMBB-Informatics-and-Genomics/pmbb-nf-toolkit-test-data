#!/usr/bin/env python3
"""Synthetic post-GWAS gene-level outputs (MAGMA / TWAS / SMR) with planted pathway overlaps.

usage: make_lists.py MSIGDB_DIR MSIGDB_PREFIX REGIONS_BED OUT_DIR PREFIX

Gene universe = MSIGDB_DIR/<MSIGDB_PREFIX>.genes.tsv rows that have a symbol and an Entrez ID
(the panel's protein-coding genes). Planted ("signal") genes = the panel members of SIGNAL_SET
plus the regions.bed anchor genes (column 5). Everything is drawn from random.Random(SEED),
whose output Python keeps stable across versions.

  MAGMA  every universe gene. Signal genes z ~ U(4.5, 8); others N(0, 1) redrawn until |z| < 3.
         P = 1 - Phi(z) (one-sided, as MAGMA reports).
  TWAS   genes "with a model": every MAGMA_TWAS signal gene + ~60% of the rest. Signal genes
         |z| ~ U(4.5, 8) with a random sign; others N(0, 1) redrawn until |z| < 3. Two-sided P.
  SMR    like TWAS, ~30% of the rest, its own signal genes.
  nominated = P < 0.05 / (genes tested in that method) (Bonferroni); only signal genes pass.

Writes PREFIX.magma.genes.out (MAGMA's own column layout), PREFIX.{magma,twas,smr}.genes.tsv,
PREFIX.scdrs.gs + PREFIX.scdrs.zscore.tsv (scDRS inputs), PREFIX.pathway_overlap.tsv and
PREFIX.truth.tsv. Run with python3 -I.
"""
import math
import os
import random
import sys

SEED = "nftk-postgwas-v1"
SIGNAL_SET = "REACTOME_PLASMA_LIPOPROTEIN_ASSEMBLY_REMODELING_AND_CLEARANCE"
# which planted genes each method nominates (symbols); the rest of the universe is null
PLANT = {
    "magma": None,  # None = every signal gene
    "twas": ["ANGPTL8", "APOB", "APOC1", "APOC2", "APOE", "LDLR", "PCSK9", "APOL1", "TCF7L2"],
    "smr": ["ANGPTL8", "APOC1", "APOE", "LDLR", "PCSK9", "TOMM40", "SAMM50", "PNPLA3"],
}
KEEP_FRACTION = {"magma": 1.0, "twas": 0.6, "smr": 0.3}
SCDRS_TOP = 20


def phi_upper(z):
    return 0.5 * math.erfc(z / math.sqrt(2))


def fmt_p(p):
    return f"{p:.6g}"


def main():
    msig_dir, msig_prefix, regions_bed, out_dir, prefix = sys.argv[1:6]
    anchors = []
    with open(regions_bed) as fh:
        for line in fh:
            anchors += line.rstrip("\n").split("\t")[4].split(";")
    universe = []
    with open(os.path.join(msig_dir, f"{msig_prefix}.genes.tsv")) as fh:
        head = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            g = dict(zip(head, line.rstrip("\n").split("\t")))
            if g["gene_symbol"] and g["entrez_id"]:
                universe.append(g)
    by_sym = {g["gene_symbol"]: g for g in universe}

    sets = []  # (collection, name, members as symbols)
    with open(os.path.join(msig_dir, f"{msig_prefix}.sets.tsv")) as fh:
        fh.readline()
        collections = []
        for line in fh:
            coll = line.split("\t", 1)[0]
            if coll not in collections:
                collections.append(coll)
    for coll in collections:
        with open(os.path.join(msig_dir, f"{msig_prefix}.{coll}.symbols.gmt")) as fh:
            for line in fh:
                f = line.rstrip("\n").split("\t")
                sets.append((coll, f[0], f[2:]))
    signal_set = [s for s in sets if s[1] == SIGNAL_SET][0][2]
    signal = sorted({s for s in signal_set if s in by_sym} | {a for a in anchors if a in by_sym})
    missing = [a for a in anchors if a not in by_sym]
    if missing:
        sys.exit(f"anchor genes not in the universe: {missing}")

    rng = random.Random(SEED)
    results = {}
    for method in ("magma", "twas", "smr"):
        planted = set(signal if PLANT[method] is None else PLANT[method])
        if not planted <= set(signal):
            sys.exit(f"{method}: planted genes outside the signal set")
        rows = []
        for g in universe:
            sym = g["gene_symbol"]
            keep = sym in planted or rng.random() < KEEP_FRACTION[method]
            if not keep:
                continue
            if sym in planted:
                z = rng.uniform(4.5, 8.0)
                if method != "magma" and rng.random() < 0.5:
                    z = -z
            else:
                z = rng.gauss(0.0, 1.0)
                while abs(z) >= 3.0:
                    z = rng.gauss(0.0, 1.0)
            p = phi_upper(z) if method == "magma" else 2 * phi_upper(abs(z))
            rows.append((g, round(z, 4), p))
        thr = 0.05 / len(rows)
        results[method] = [(g, z, p, p < thr) for g, z, p in rows]
        nominated = {g["gene_symbol"] for g, _, _, n in results[method] if n}
        if nominated != planted:
            sys.exit(f"{method}: nominated genes differ from planted genes")

    for method, rows in results.items():
        with open(os.path.join(out_dir, f"{prefix}.{method}.genes.tsv"), "w") as fh:
            fh.write("ensembl_gene_id\tgene_symbol\tentrez_id\tchrom\tstart\tend\tzscore\tpvalue\tnominated\tmethod\n")
            for g, z, p, n in rows:
                fh.write("\t".join([g["ensembl_gene_id"], g["gene_symbol"], g["entrez_id"], g["chrom"], g["start"],
                                    g["end"], f"{z:.4f}", fmt_p(p), "TRUE" if n else "FALSE", method]) + "\n")

    # MAGMA --gene-results layout (.genes.out). CHR is numeric there, as MAGMA writes it.
    with open(os.path.join(out_dir, f"{prefix}.magma.genes.out"), "w") as fh:
        fh.write(f"{'GENE':<10} {'CHR':>4} {'START':>10} {'STOP':>10} {'NSNPS':>6} {'NPARAM':>6} {'N':>6} {'ZSTAT':>9} {'P':>12}\n")
        for g, z, p, _ in results["magma"]:
            length = int(g["end"]) - int(g["start"]) + 1
            nsnps = max(2, min(400, length // 400))
            nparam = max(1, nsnps // 4)
            fh.write(f"{g['entrez_id']:<10} {g['chrom'][3:]:>4} {g['start']:>10} {g['end']:>10} {nsnps:>6} {nparam:>6} {500:>6} {z:>9.4f} {p:>12.6g}\n")

    # scDRS: gene-set file (top genes by MAGMA z, weight = z) and the z-score file for munge-gs
    magma = sorted(results["magma"], key=lambda r: (-r[1], r[0]["gene_symbol"]))
    with open(os.path.join(out_dir, f"{prefix}.scdrs.gs"), "w") as fh:
        fh.write("TRAIT\tGENESET\n")
        fh.write("nftk_magma\t" + ",".join(f"{g['gene_symbol']}:{z:.4f}" for g, z, _, _ in magma[:SCDRS_TOP]) + "\n")
    with open(os.path.join(out_dir, f"{prefix}.scdrs.zscore.tsv"), "w") as fh:
        fh.write("GENE\tnftk_magma\n")
        for g, z, _, _ in sorted(results["magma"], key=lambda r: r[0]["gene_symbol"]):
            fh.write(f"{g['gene_symbol']}\t{z:.4f}\n")

    # overlap of the aggregate nominated list with every gene set in the MSigDB fixture
    agg = {g["gene_symbol"] for rows in results.values() for g, _, _, n in rows if n}
    with open(os.path.join(out_dir, f"{prefix}.pathway_overlap.tsv"), "w") as fh:
        fh.write("collection\tset_name\tn_genes\tn_nominated\tnominated_genes\n")
        for coll, name, members in sets:
            ov = sorted(set(members) & agg)
            fh.write(f"{coll}\t{name}\t{len(members)}\t{len(ov)}\t{','.join(ov)}\n")

    with open(os.path.join(out_dir, f"{prefix}.truth.tsv"), "w") as fh:
        fh.write("kind\tid\tdetail\texpected\n")
        for sym in signal:
            hit = [m for m in ("magma", "twas", "smr") if any(g["gene_symbol"] == sym and n for g, _, _, n in results[m])]
            fh.write(f"gene\t{sym}\t{by_sym[sym]['ensembl_gene_id']}\tnominated by {';'.join(hit)}\n")
        fh.write(f"gene\t(all other genes)\t\tnot nominated by any method\n")
        for coll, name, members in sets:
            if name in (SIGNAL_SET, "BIOCARTA_NFTK_SYNTH_01"):
                fh.write(f"gene_set\t{name}\t{coll}\tenriched in the aggregate list\n")
            elif name.startswith("NFTK_NULL_"):
                fh.write(f"gene_set\t{name}\t{coll}\tno overlap with any nominated gene\n")
        for coll, name, members in sets:
            if name.startswith("NFTK_NULL_") and set(members) & agg:
                sys.exit(f"null set {name} overlaps nominated genes")


if __name__ == "__main__":
    main()
