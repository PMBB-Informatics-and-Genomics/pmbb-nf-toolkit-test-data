#!/usr/bin/env python3
"""BUILD_PLAN D1 checks for the region panel. Reads cached upstream files and
prints a markdown report (per-region table + panel totals + pass/fail).

usage: panel_checks.py <regions.bed> <backbone.bed> <ensembl.gtf.gz>
                       <clinvar_panel.vcf.gz> <gwas_catalog.zip>
                       <gtex_egenes_dir> <kg_sites.tsv>
kg_sites.tsv: CHROM POS REF ALT, one line per biallelic record present (AC>0)
in the 500-sample 1000G subset, panel regions only.
"""
import collections
import gzip
import io
import json
import os
import re
import sys
import zipfile

PLP = re.compile(r"^(Pathogenic|Likely_pathogenic|Pathogenic/Likely_pathogenic)"
                 r"(\||,|;|$)")


def read_regions(path):
    regs = []
    with open(path) as fh:
        for line in fh:
            c, s, e, name, anchors = line.rstrip("\n").split("\t")[:5]
            regs.append((name, c, int(s), int(e), anchors))
    return regs


def region_of(regs, chrom, pos):
    for name, c, s, e, _ in regs:
        if c == chrom and s < pos <= e:
            return name
    return None


def main(regions_bed, backbone_bed, gtf, clinvar, gwas_zip, gtex_dir, kg_sites):
    regs = read_regions(regions_bed)
    names = [r[0] for r in regs]

    # Ensembl 113 protein-coding genes overlapping each region.
    genes = collections.defaultdict(dict)   # region -> gene_id -> symbol
    gid_re = re.compile(r'gene_id "([^"]+)"')
    gname_re = re.compile(r'gene_name "([^"]+)"')
    with gzip.open(gtf, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.split("\t", 9)
            if f[2] != "gene" or 'gene_biotype "protein_coding"' not in f[8]:
                continue
            chrom, s, e = "chr" + f[0], int(f[3]), int(f[4])
            for name, c, rs, re_, _ in regs:
                if c == chrom and s <= re_ and e > rs:
                    gid = gid_re.search(f[8]).group(1)
                    m = gname_re.search(f[8])
                    genes[name][gid] = m.group(1) if m else gid

    # ClinVar P/LP (CLNSIG starts with Pathogenic / Likely_pathogenic;
    # conflicting interpretations excluded).
    plp_sites = collections.Counter()
    plp_gene = collections.defaultdict(collections.Counter)
    with gzip.open(clinvar, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.split("\t", 8)
            info = dict(kv.split("=", 1) if "=" in kv else (kv, "")
                        for kv in f[7].rstrip("\n").split(";"))
            if not PLP.match(info.get("CLNSIG", "")):
                continue
            reg = region_of(regs, "chr" + f[0], int(f[1]))
            if reg is None:
                continue
            plp_sites[reg] += 1
            for g in info.get("GENEINFO", "").split("|"):
                if g:
                    plp_gene[reg][g.split(":")[0]] += 1

    # GWAS Catalog: associations with p < 5e-8, unique lead SNPs per region.
    gw_snps = collections.defaultdict(set)
    gw_traits = collections.defaultdict(collections.Counter)
    with zipfile.ZipFile(gwas_zip) as z:
        member = z.namelist()[0]
        with io.TextIOWrapper(z.open(member), encoding="utf-8") as fh:
            hdr = fh.readline().rstrip("\n").split("\t")
            ic, ip, ipv = hdr.index("CHR_ID"), hdr.index("CHR_POS"), hdr.index("P-VALUE")
            isnp, itr = hdr.index("SNPS"), hdr.index("DISEASE/TRAIT")
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if len(f) <= max(ic, ip, ipv) or not f[ip].isdigit():
                    continue
                try:
                    p = float(f[ipv])
                except ValueError:
                    continue
                if p >= 5e-8:
                    continue
                reg = region_of(regs, "chr" + f[ic], int(f[ip]))
                if reg:
                    gw_snps[reg].add(f[isnp])
                    gw_traits[reg][f[itr]] += 1

    # GTEx v8 significant eGenes (proxy for PredictDB MASHR model genes).
    egenes = {}
    for fn in sorted(os.listdir(gtex_dir)):
        if fn.endswith(".json"):
            with open(os.path.join(gtex_dir, fn)) as fh:
                d = json.load(fh)
            egenes[fn[:-5]] = {x["gencodeId"].split(".")[0] for x in d["data"]}
    eg_region = {}
    for name in names:
        hit = set()
        for t, ids in egenes.items():
            hit |= {genes[name][g] for g in genes[name] if g in ids}
        eg_region[name] = sorted(hit)

    # 1000G subset: indels and multiallelic positions per region.
    indels, snvs, recs = collections.Counter(), collections.Counter(), collections.Counter()
    pos_count = collections.defaultdict(collections.Counter)
    with open(kg_sites) as fh:
        for line in fh:
            c, p, ref, alt = line.split()
            reg = region_of(regs, c, int(p))
            if reg is None:
                continue
            recs[reg] += 1
            if len(ref) == 1 and len(alt) == 1:
                snvs[reg] += 1
            elif re.fullmatch(r"[ACGTN]+", alt) and len(ref) != len(alt):
                indels[reg] += 1
            pos_count[reg][p] += 1
    multi = {r: sum(1 for v in pos_count[r].values() if v > 1) for r in names}

    with open(backbone_bed) as fh:
        n_backbone = sum(1 for _ in fh)

    out = []
    out.append("| Region | Coordinates (GRCh38) | Anchors | Protein-coding genes | "
               "ClinVar P/LP sites | Top P/LP genes | GWAS p<5e-8 SNPs | "
               "GTEx v8 eGenes (blood/liver) | 1000G records (SNV / indel / multiallelic pos) |")
    out.append("|---|---|---|---|---|---|---|---|---|")
    for name, c, s, e, anchors in regs:
        top = ", ".join(f"{g} {n}" for g, n in plp_gene[name].most_common(3))
        out.append(f"| {name} | {c}:{s + 1:,}-{e:,} | {anchors} | {len(genes[name])} | "
                   f"{plp_sites[name]} | {top} | {len(gw_snps[name])} | "
                   f"{len(eg_region[name])} | {recs[name]:,} ({snvs[name]:,} / "
                   f"{indels[name]:,} / {multi[name]}) |")
    tot_genes = len({g for n in names for g in genes[n]})
    tot = {
        "protein-coding genes (>= 20)": (tot_genes, tot_genes >= 20),
        "ClinVar P/LP sites (>= 50)": (sum(plp_sites.values()), sum(plp_sites.values()) >= 50),
        "GWAS Catalog p<5e-8 lead SNPs (>= 5)": (
            len(set().union(*gw_snps.values())), len(set().union(*gw_snps.values())) >= 5),
        "multiallelic positions in 1000G subset (>= 1)": (sum(multi.values()), sum(multi.values()) >= 1),
        "indels in 1000G subset (>= 50)": (sum(indels.values()), sum(indels.values()) >= 50),
        "backbone HapMap3 SNPs on chr22 (>= 10,000)": (n_backbone, n_backbone >= 10000),
        "regions with a GTEx v8 eGene (>= 3)": (
            sum(1 for n in names if eg_region[n]), sum(1 for n in names if eg_region[n]) >= 3),
    }
    per_region_ok = all(
        any(v >= 5 for v in plp_gene[n].values()) or gw_snps[n] for n in names)
    tot["every region: gene with >= 5 P/LP or a GWAS hit"] = (per_region_ok, per_region_ok)
    out.append("")
    out.append("| Panel check | Value | Pass |")
    out.append("|---|---|---|")
    for k, (v, ok) in tot.items():
        out.append(f"| {k} | {v:,} | {'yes' if ok else 'NO'} |" if not isinstance(v, bool)
                   else f"| {k} | {v} | {'yes' if ok else 'NO'} |")
    out.append("")
    out.append("Top GWAS Catalog traits per region (p<5e-8 associations):")
    out.append("")
    for n in names:
        out.append(f"- {n}: " + "; ".join(f"{t} ({k})" for t, k in gw_traits[n].most_common(3)))
    print("\n".join(out))
    if not all(ok for _, ok in tot.values()):
        sys.exit(1)


if __name__ == "__main__":
    if len(sys.argv) != 8:
        sys.exit(__doc__)
    main(*sys.argv[1:])
