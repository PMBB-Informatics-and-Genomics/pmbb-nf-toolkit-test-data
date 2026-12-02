#!/usr/bin/env python3
"""Simulate GWAS summary statistics from the core genotype fixture's LD (inventory recipe option B).

Model (per ancestry a, per LD block b, per trait t; DECISIONS entry "simulated sumstats"):
  z_b = sqrt(N) * (R_b o T_b) @ s_b + e_b,   e_b ~ MVN(0, R_b)
where R_b is the LD (correlation) matrix of block b in the 100 samples of ancestry a in the core
fixture, s_b = beta * sd(x) are the standardized causal effects, and T_b is a Gaussian distance
taper exp(-(d / 250 kb)^2) that damps the spurious long-range correlations of a 100-sample LD
matrix in the signal term (only the columns of causal variants are formed). The noise
e = Xs' g / sqrt(n), g ~ N(0, I_n), has covariance exactly R_b, so the null part of z is
consistent with the fixture LD that pipelines use as their LD reference.

Blocks: each panel region R1-R7, and the chr22 backbone in 1 Mb bins. LD between blocks is ignored.

Traits (all on a variance-1 scale; binary traits on the observed scale of the case-control sample):
  qt1  quantitative  polygenic + APOE rs7412 / rs429358 + PCSK9 R46L
  qt2  quantitative  polygenic (rg 0.5 with qt1) + PNPLA3 rs738409
  bt1  binary        ALPHA * (all qt1 genetic effects) + own polygenic + TCF7L2 rs7903146  (MR truth)
  bt2  binary        own polygenic (rg 0 with others) + APOL1 G1 + G2 (AFR-specific)
Polygenic effects: N_CAUSAL variants, standardized-effect draws, correlated across traits and
across ancestries (RHO_ANC), scaled so the polygenic h2 in EUR equals the target.

Outputs go to --out; files listed in --out/.to_compress are bgzipped by the caller.
"""
import argparse
import hashlib
import math
import os
import sys
from statistics import NormalDist

import numpy as np
import pandas as pd

SEED = "nftk-sumstats-v1"
ANCESTRIES = ["EUR", "AFR", "EAS"]
MAF_MIN = 0.01          # per-ancestry MAF floor (>= 2 copies in 200 alleles)
N_CAUSAL = 1000         # polygenic causal variants (shared across traits and ancestries)
RHO_ANC = 0.8           # correlation of per-allele polygenic effects between ancestries
RG_QT1_QT2 = 0.5        # correlation of polygenic effects qt1-qt2 (all other pairs 0)
ALPHA_QT1_BT1 = 0.3     # causal effect of qt1 on bt1 (per SD), applied to every qt1 genetic effect
BACKBONE_BIN = 1_000_000
TAPER_BP = 250_000      # mean term uses R * exp(-(d / TAPER_BP)^2): damps spurious long-range LD of n = 100

TRAITS = {
    # name: type, polygenic h2 target (EUR), case fraction P, population prevalence K
    "qt1": dict(type="quant", h2_poly=0.02),
    "qt2": dict(type="quant", h2_poly=0.02),
    "bt1": dict(type="bin", h2_poly=0.015, P=0.2, K=0.10),
    "bt2": dict(type="bin", h2_poly=0.015, P=0.3, K=0.05),
}
TRAIT_NAMES = list(TRAITS)

# Planted effects: per-allele beta (of the ALT allele) is set so the variant explains `ve` of the
# trait variance in `ref_anc` (beta = sign * sqrt(ve / 2pq)), or given directly as `beta`.
PLANTED = [
    dict(trait="qt1", variant_id="chr19:44908822:C:T", rsid="rs7412", gene="APOE", label="APOE e2 (rs7412 T)", sign=-1, ve=0.010, ref_anc="EUR"),
    dict(trait="qt1", variant_id="chr19:44908684:T:C", rsid="rs429358", gene="APOE", label="APOE e4 (rs429358 C)", sign=+1, ve=0.008, ref_anc="EUR"),
    dict(trait="qt1", variant_id="chr1:55039974:G:T", rsid="rs11591147", gene="PCSK9", label="PCSK9 R46L (rare, low-frequency)", beta=-0.5),
    dict(trait="qt2", variant_id="chr22:43928847:C:G", rsid="rs738409", gene="PNPLA3", label="PNPLA3 I148M", sign=+1, ve=0.010, ref_anc="EUR"),
    dict(trait="bt1", variant_id="chr10:112998590:C:T", rsid="rs7903146", gene="TCF7L2", label="TCF7L2 non-coding", sign=+1, ve=0.005, ref_anc="EUR"),
    dict(trait="bt2", variant_id="chr22:36265860:A:G", rsid="rs73885319", gene="APOL1", label="APOL1 G1 (S342G); AFR-specific", sign=+1, ve=0.0075, ref_anc="AFR"),
    dict(trait="bt2", variant_id="chr22:36265995:AATAATT:A", rsid="rs71785313", gene="APOL1", label="APOL1 G2 (6 bp deletion); AFR-specific", sign=+1, ve=0.0075, ref_anc="AFR"),
]

# rsIDs for planted variants that are not HapMap3 SNPs (the sumstats rsid column is HapMap3 otherwise)
KNOWN_RSIDS = {pl["variant_id"]: pl["rsid"] for pl in PLANTED}
KNOWN_RSIDS["chr22:36265988:T:G"] = "rs60910145"   # APOL1 G1 second SNP (I384M), in full LD with rs73885319

CORE_COHORTS = [("EUR", "EUR", 50000), ("AFR", "AFR", 20000), ("EAS", "EAS", 30000)]
HM3_COHORTS = CORE_COHORTS + [("POP1", "EUR", 30000), ("POP2", "AFR", 15000), ("POP3", "EAS", 20000)]
HM3_PHENO = {"qt1": "quant_PHENO1", "qt2": "quant_PHENO2", "bt1": "bin_PHENO1", "bt2": "bin_PHENO2"}


def seed_of(label):
    return int.from_bytes(hashlib.sha256(f"{SEED}:{label}".encode()).digest()[:8], "big")


def read_bed(prefix, n_samples, n_variants):
    """ALT allele counts (int8, variants x samples). bim col 5 (A1) = ALT, so code 00 = 2 ALT."""
    raw = np.fromfile(prefix + ".bed", dtype=np.uint8)
    if raw[:3].tolist() != [0x6C, 0x1B, 0x01]:
        sys.exit("not a variant-major PLINK .bed")
    bpv = (n_samples + 3) // 4
    raw = raw[3:].reshape(n_variants, bpv)
    codes = (raw[:, :, None] >> np.array([0, 2, 4, 6], dtype=np.uint8)) & 3
    codes = codes.reshape(n_variants, bpv * 4)[:, :n_samples]
    if (codes == 1).any():
        sys.exit("missing genotypes in the core fixture (not expected)")
    lut = np.array([2, -1, 1, 0], dtype=np.int8)
    return lut[codes]


def fmt(x, spec):
    return [format(v, spec) for v in x]


def p_from_z(z):
    p = np.array([math.erfc(abs(v) / math.sqrt(2.0)) for v in z])
    if (p <= 0).any():
        sys.exit("p-value underflow: |z| too large; lower the planted effects")
    return p


class Ancestry:
    """Genotypes of one ancestry restricted to variants with MAF >= MAF_MIN, split into blocks."""

    def __init__(self, name, geno, block_ids, pos):
        self.name = name
        n = geno.shape[1]
        self.n = n
        ac = geno.sum(axis=1, dtype=np.int64)
        self.p_all = ac / (2.0 * n)
        maf = np.minimum(self.p_all, 1 - self.p_all)
        self.keep = maf >= MAF_MIN - 1e-12
        self.idx = np.flatnonzero(self.keep)
        g = geno[self.idx].astype(np.float64)
        self.p = self.p_all[self.idx]
        gc = g - g.mean(axis=1, keepdims=True)
        self.sd = np.sqrt((gc ** 2).mean(axis=1))
        self.blocks = []
        bid = block_ids[self.idx]
        kpos = pos[self.idx].astype(np.float64)
        # blocks in panel order (block_ids are already in genomic order)
        for b in pd.unique(bid):
            sel = np.flatnonzero(bid == b)
            xc = gc[sel].T                       # n x m (centered allele counts)
            xs = xc / self.sd[sel]               # n x m (standardized)
            self.blocks.append((b, sel, xc, xs, kpos[sel]))

    def genetic_values(self, beta_kept):
        """Per-block genetic values (n-vectors) for per-allele effects on the kept variants."""
        return [xc @ beta_kept[sel] for _, sel, xc, _, _ in self.blocks]

    def var(self, beta_kept):
        return float(sum(np.mean(gv ** 2) for gv in self.genetic_values(beta_kept)))

    def cov(self, b1, b2):
        g1, g2 = self.genetic_values(b1), self.genetic_values(b2)
        return float(sum(np.mean(a * b) for a, b in zip(g1, g2)))

    def z(self, beta_kept, n_gwas, rng):
        """z = sqrt(N) * (R o T) s + e,  e ~ MVN(0, R), per block; T = Gaussian distance taper."""
        out = np.empty(len(self.idx))
        for _, sel, xc, xs, bpos in self.blocks:
            b = beta_kept[sel]
            c = np.flatnonzero(b)
            mean = np.zeros(len(sel))
            if len(c):
                r = (xs.T @ xs[:, c]) / self.n                       # m x c correlations
                taper = np.exp(-(((bpos[:, None] - bpos[None, c]) / TAPER_BP) ** 2))
                s = b[c] * self.sd[sel][c]                          # standardized effects
                mean = math.sqrt(n_gwas) * ((r * taper) @ s)
            noise = (xs.T @ rng.standard_normal(self.n)) / math.sqrt(self.n)
            out[sel] = mean + noise
        return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bfile", required=True)
    ap.add_argument("--samples", required=True)
    ap.add_argument("--hm3", required=True)
    ap.add_argument("--regions", required=True)
    ap.add_argument("--mode", choices=["core", "hm3"], required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--prefix", required=True)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    to_compress = []

    bim = pd.read_csv(a.bfile + ".bim", sep="\t", header=None, names=["chrom", "id", "cm", "pos", "alt", "ref"],
                      dtype={"chrom": str, "id": str, "pos": np.int64, "alt": str, "ref": str})
    fam = pd.read_csv(a.bfile + ".fam", sep=r"\s+", header=None, usecols=[1], names=["iid"], dtype=str)
    samples = pd.read_csv(a.samples, sep="\t", dtype=str)
    if fam["iid"].tolist() != samples["sample"].tolist():
        sys.exit("fam sample order differs from samples.tsv")
    chrom_order = {c: i for i, c in enumerate(pd.unique(bim["chrom"]))}
    key = list(zip(bim["chrom"].map(chrom_order), bim["pos"]))
    if key != sorted(key):
        sys.exit("bim is not sorted by chromosome and position")
    geno = read_bed(a.bfile, len(fam), len(bim))
    if not (bim["id"] == bim["chrom"] + ":" + bim["pos"].astype(str) + ":" + bim["ref"] + ":" + bim["alt"]).all():
        sys.exit("unexpected variant IDs")

    # rsIDs from HapMap 3.3 (same SNP if chr:pos match and alleles match in either orientation)
    hm = pd.read_csv(a.hm3, sep="\t", header=None, names=["hid", "rsid"], dtype=str)
    rs = dict(zip(hm["hid"], hm["rsid"]))
    for hid, r in zip(hm["hid"], hm["rsid"]):
        c, p, ref, alt = hid.split(":")
        rs.setdefault(f"{c}:{p}:{alt}:{ref}", r)
    bim["is_hm3"] = bim["id"].isin(rs.keys())
    for vid, r in KNOWN_RSIDS.items():
        rs.setdefault(vid, r)
    bim["rsid"] = bim["id"].map(rs).fillna("NA")

    # LD blocks: R1-R7 as defined in regions.bed; the chr22 backbone in 1 Mb bins
    regions = pd.read_csv(a.regions, sep="\t", header=None, usecols=[0, 1, 2, 3], names=["chrom", "start0", "end", "rid"])
    block = np.array([f"{c}:bin{(p - 1) // BACKBONE_BIN}" for c, p in zip(bim["chrom"], bim["pos"])], dtype=object)
    in_region = np.zeros(len(bim), dtype=bool)
    for r in regions.itertuples():
        m = ((bim["chrom"] == r.chrom) & (bim["pos"] > r.start0) & (bim["pos"] <= r.end)).to_numpy()
        block[m] = r.rid
        in_region |= m
    if (~in_region & (bim["chrom"] != "chr22").to_numpy()).any():
        sys.exit("variant outside regions.bed and not on the chr22 backbone")

    anc = {}
    for an in ANCESTRIES:
        cols = np.flatnonzero((samples["superpopulation"] == an).to_numpy())
        anc[an] = Ancestry(an, geno[:, cols], block, bim["pos"].to_numpy())
    pool = np.concatenate([np.flatnonzero((samples["superpopulation"] == an).to_numpy()) for an in ANCESTRIES])
    p_pool = geno[:, pool].sum(axis=1, dtype=np.int64) / (2.0 * len(pool))
    union = np.zeros(len(bim), dtype=bool)
    for an in ANCESTRIES:
        union |= anc[an].keep

    id2row = {v: i for i, v in enumerate(bim["id"])}
    planted_rows = []
    for pl in PLANTED:
        if pl["variant_id"] not in id2row:
            sys.exit(f"planted variant {pl['variant_id']} not in the core fixture")
        planted_rows.append(id2row[pl["variant_id"]])

    # ---- polygenic effects -----------------------------------------------------------------
    rng = np.random.default_rng(seed_of("effects"))
    candidates = np.setdiff1d(np.flatnonzero(union), np.array(planted_rows))
    causal = np.sort(rng.choice(candidates, size=N_CAUSAL, replace=False))
    c_trait = np.eye(len(TRAIT_NAMES))
    i1, i2 = TRAIT_NAMES.index("qt1"), TRAIT_NAMES.index("qt2")
    c_trait[i1, i2] = c_trait[i2, i1] = RG_QT1_QT2
    c_anc = np.full((len(ANCESTRIES), len(ANCESTRIES)), RHO_ANC)
    np.fill_diagonal(c_anc, 1.0)
    chol = np.linalg.cholesky(np.kron(c_trait, c_anc))
    draws = rng.standard_normal((N_CAUSAL, len(TRAIT_NAMES) * len(ANCESTRIES))) @ chol.T
    draws = draws.reshape(N_CAUSAL, len(TRAIT_NAMES), len(ANCESTRIES))
    draws /= np.sqrt(2 * p_pool[causal] * (1 - p_pool[causal]))[:, None, None]   # per-allele

    def full(vec_causal):
        v = np.zeros(len(bim))
        v[causal] = vec_causal
        return v

    def kept(an, v):
        return v[anc[an].idx]

    poly = {}   # (trait, ancestry) -> per-allele effect vector over all bim rows
    for ti, t in enumerate(TRAIT_NAMES):
        for ai, an in enumerate(ANCESTRIES):
            poly[(t, an)] = full(draws[:, ti, ai])
        scale = math.sqrt(TRAITS[t]["h2_poly"] / anc["EUR"].var(kept("EUR", poly[(t, "EUR")])))
        for an in ANCESTRIES:
            poly[(t, an)] *= scale

    # ---- planted effects (same per-allele beta in every ancestry) ----------------------------
    planted_beta = np.zeros((len(TRAIT_NAMES), len(bim)))
    for pl, row in zip(PLANTED, planted_rows):
        if "beta" in pl:
            b = pl["beta"]
        else:
            ra = anc[pl["ref_anc"]]
            if not ra.keep[row]:
                sys.exit(f"{pl['variant_id']} is below MAF {MAF_MIN} in {pl['ref_anc']}")
            p = ra.p_all[row]
            b = pl["sign"] * math.sqrt(pl["ve"] / (2 * p * (1 - p)))
        pl["beta"] = b
        planted_beta[TRAIT_NAMES.index(pl["trait"]), row] += b

    effects = {}
    for an in ANCESTRIES:
        e = {t: poly[(t, an)] + planted_beta[TRAIT_NAMES.index(t)] for t in TRAIT_NAMES}
        e["bt1"] = e["bt1"] + ALPHA_QT1_BT1 * e["qt1"]
        effects[an] = e

    # ---- truth tables -------------------------------------------------------------------------
    def h2_liab(h2_obs, P, K):
        t = NormalDist().inv_cdf(1 - K)
        z = NormalDist().pdf(t)
        return h2_obs * K ** 2 * (1 - K) ** 2 / (P * (1 - P) * z ** 2)

    trait_rows, rg_rows = [], []
    for an in ANCESTRIES:
        A = anc[an]
        for t in TRAIT_NAMES:
            cfg = TRAITS[t]
            h2 = A.var(kept(an, effects[an][t]))
            h2p = A.var(kept(an, poly[(t, an)]))
            n_causal = int(np.count_nonzero(kept(an, effects[an][t])))
            trait_rows.append(dict(
                ancestry=an, trait=t, trait_type=cfg["type"],
                h2_poly_target_eur=cfg["h2_poly"], h2_poly=h2p, h2_total=h2,
                h2_liability=h2_liab(h2, cfg["P"], cfg["K"]) if cfg["type"] == "bin" else float("nan"),
                case_fraction=cfg.get("P", float("nan")), prevalence=cfg.get("K", float("nan")),
                n_causal_variants=n_causal))
        for i, t1 in enumerate(TRAIT_NAMES):
            for t2 in TRAIT_NAMES[i + 1:]:
                b1, b2 = kept(an, effects[an][t1]), kept(an, effects[an][t2])
                rg = A.cov(b1, b2) / math.sqrt(A.var(b1) * A.var(b2))
                rg_rows.append(dict(kind="trait", ancestry=an, trait1=t1, trait2=t2, rg=rg))
    for t in TRAIT_NAMES:   # cross-ancestry correlation of standardized polygenic causal effects
        for i, a1 in enumerate(ANCESTRIES):
            for a2 in ANCESTRIES[i + 1:]:
                m = anc[a1].keep[causal] & anc[a2].keep[causal]
                s1 = poly[(t, a1)][causal][m] * np.sqrt(2 * anc[a1].p_all[causal][m] * (1 - anc[a1].p_all[causal][m]))
                s2 = poly[(t, a2)][causal][m] * np.sqrt(2 * anc[a2].p_all[causal][m] * (1 - anc[a2].p_all[causal][m]))
                rg_rows.append(dict(kind="cross_ancestry_effect_corr", ancestry=f"{a1}-{a2}", trait1=t, trait2=t,
                                    rg=float(np.corrcoef(s1, s2)[0, 1])))

    def write_tsv(df, name, compress=False, float_spec=".6g"):
        path = os.path.join(a.out, name)
        out = df.copy()
        for c in out.columns:
            if out[c].dtype.kind == "f":
                out[c] = ["NA" if not np.isfinite(v) else format(v, float_spec) for v in out[c]]
        out.to_csv(path, sep="\t", index=False, lineterminator="\n")
        if compress:
            to_compress.append(name)

    pre = a.prefix
    write_tsv(pd.DataFrame(trait_rows), f"{pre}.truth_traits.tsv")
    write_tsv(pd.DataFrame(rg_rows), f"{pre}.truth_rg.tsv")
    params = [
        ("seed", SEED), ("ancestries", ",".join(ANCESTRIES)), ("maf_min_per_ancestry", MAF_MIN),
        ("n_causal_polygenic", N_CAUSAL), ("rho_ancestry_effects", RHO_ANC),
        ("rg_polygenic_qt1_qt2", RG_QT1_QT2), ("causal_effect_qt1_on_bt1", ALPHA_QT1_BT1),
        ("ld_blocks", "R1-R7 from regions.bed; chr22 backbone in 1 Mb bins; no LD between blocks"),
        ("z_model", "z = sqrt(N) * (R o T) s + e, e ~ MVN(0, R); R = block LD in the ancestry's 100 samples; T = exp(-(d/250kb)^2)"),
        ("ld_samples", "100 per ancestry from the core fixture (samples.tsv superpopulation)"),
        ("trait_scale", "variance 1; binary traits on the observed scale of the case-control sample"),
    ]
    pd.DataFrame(params, columns=["key", "value"]).to_csv(os.path.join(a.out, f"{pre}.truth_params.tsv"), sep="\t", index=False, lineterminator="\n")

    cohorts = CORE_COHORTS if a.mode == "core" else HM3_COHORTS
    planted_out = []
    for pl, row in zip(PLANTED, planted_rows):
        r = dict(trait=pl["trait"], variant_id=pl["variant_id"], rsid=pl["rsid"], gene=pl["gene"], label=pl["label"],
                 effect_allele=bim["alt"][row], beta_per_allele=pl["beta"])
        for an in ANCESTRIES:
            A = anc[an]
            r[f"eaf_{an}"] = A.p_all[row]
            r[f"ve_{an}"] = 2 * A.p_all[row] * (1 - A.p_all[row]) * pl["beta"] ** 2 if A.keep[row] else 0.0
            r[f"in_sumstats_{an}"] = "yes" if A.keep[row] else "no (MAF < 0.01)"
        planted_out.append(r)
    write_tsv(pd.DataFrame(planted_out), f"{pre}.truth_planted.tsv")

    eff_rows = np.flatnonzero(np.any([effects[an][t] != 0 for an in ANCESTRIES for t in TRAIT_NAMES], axis=0))
    eff = pd.DataFrame({"variant_id": bim["id"].to_numpy()[eff_rows], "rsid": bim["rsid"].to_numpy()[eff_rows],
                        "effect_allele": bim["alt"].to_numpy()[eff_rows]})
    for t in TRAIT_NAMES:
        for an in ANCESTRIES:
            v = effects[an][t][eff_rows].copy()
            v[~anc[an].keep[eff_rows]] = np.nan   # not in this ancestry's sumstats
            eff[f"beta_{t}_{an}"] = v
    write_tsv(eff, f"{pre}.truth_effects.tsv", compress=True)

    # ---- per-cohort sumstats ------------------------------------------------------------------
    hm3_mask = bim["is_hm3"].to_numpy()
    manifest = []
    for label, an, n_gwas in cohorts:
        A = anc[an]
        rows = A.idx
        sub = bim.iloc[rows]
        p = A.p
        for t in TRAIT_NAMES:
            cfg = TRAITS[t]
            z = A.z(kept(an, effects[an][t]), n_gwas, np.random.default_rng(seed_of(f"noise:{label}:{t}")))
            if cfg["type"] == "bin":
                n_cases = int(round(cfg["P"] * n_gwas))
                se = 1.0 / np.sqrt(2 * p * (1 - p) * n_gwas * cfg["P"] * (1 - cfg["P"]))
            else:
                n_cases = None
                se = 1.0 / np.sqrt(2 * p * (1 - p) * n_gwas)
            beta = z * se
            pv = p_from_z(z)
            if a.mode == "core":
                name = f"{pre}.{label}.{t}.tsv"
                d = {
                    "chromosome": sub["chrom"].str.replace("chr", "", regex=False).to_numpy(),
                    "base_pair_location": sub["pos"].to_numpy(),
                    "effect_allele": sub["alt"].to_numpy(),
                    "other_allele": sub["ref"].to_numpy(),
                    "beta": fmt(beta, ".6g"),
                    "standard_error": fmt(se, ".6g"),
                    "effect_allele_frequency": fmt(p, ".4g"),
                    "p_value": fmt(pv, ".4g"),
                    "variant_id": sub["id"].to_numpy(),
                    "n": n_gwas,
                    "rsid": sub["rsid"].to_numpy(),
                }
                if n_cases is not None:
                    d["n_cases"] = n_cases
                    d["n_controls"] = n_gwas - n_cases
                keep_rows = np.ones(len(rows), dtype=bool)
            else:
                name = f"{label}.{HM3_PHENO[t]}.sumstats.sim.txt"
                keep_rows = hm3_mask[rows]
                s = sub[keep_rows]
                d = {
                    "RSID": s["rsid"].to_numpy(),
                    "ID_CHR:POS": (s["chrom"] + ":" + s["pos"].astype(str)).to_numpy(),
                    "ID_CHR:POS:REF:ALT": s["id"].to_numpy(),
                    "#CHROM": s["chrom"].to_numpy(),
                    "BP": s["pos"].to_numpy(),
                    "A1": s["alt"].to_numpy(),
                    "A2": s["ref"].to_numpy(),
                    "BETA": fmt(beta[keep_rows], ".6g"),
                }
                if n_cases is not None:
                    d["OR"] = fmt(np.exp(beta[keep_rows]), ".6g")
                d["SE"] = fmt(se[keep_rows], ".6g")
                d["P"] = fmt(pv[keep_rows], ".4g")
                d["A1_FREQ"] = fmt(p[keep_rows], ".4g")
                d["N"] = n_gwas
                if n_cases is not None:
                    d["N_CASES"] = n_cases
                    d["N_CONTROLS"] = n_gwas - n_cases
            pd.DataFrame(d).to_csv(os.path.join(a.out, name), sep="\t", index=False, lineterminator="\n")
            to_compress.append(name)
            manifest.append(dict(file=name + ".gz", cohort=label, ld_ancestry=an, trait=t,
                                 pheno=HM3_PHENO[t] if a.mode == "hm3" else t, trait_type=cfg["type"], n=n_gwas,
                                 n_cases=n_cases if n_cases is not None else "NA",
                                 n_controls=(n_gwas - n_cases) if n_cases is not None else "NA",
                                 n_variants=int(keep_rows.sum()),
                                 n_p_lt_5e8=int((pv[keep_rows] < 5e-8).sum()),
                                 min_p=format(float(pv[keep_rows].min()), ".3g")))
    pd.DataFrame(manifest).to_csv(os.path.join(a.out, f"{pre}.manifest.tsv"), sep="\t", index=False, lineterminator="\n")

    with open(os.path.join(a.out, ".to_compress"), "w") as fh:
        fh.write("\n".join(to_compress) + "\n")


if __name__ == "__main__":
    main()
