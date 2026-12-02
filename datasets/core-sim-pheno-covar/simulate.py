"""Simulated phenotypes and covariates for the 500 core-fixture samples (CORE_SIM_PHENO_COVAR).

Usage: python3 -I simulate.py <samples.tsv> <pcs.eigenvec> <causal.raw> <ldlr_burden_ids.txt> <out_dir> <work_dir>

  samples.tsv           datasets/_common/samples.tsv (sample, population, superpopulation, sex)
  pcs.eigenvec          plink2 --pca output (#FID IID PC1..PC10), samples.tsv order
  causal.raw            plink2 --export A (ALT allele counts) for every causal variant
  ldlr_burden_ids.txt   IDs of the rare LDLR variants that make up the burden term
  out_dir               gets core_sim_pheno_covar.csv, .columns.tsv, truth.tsv, sex_specific_phenos.txt
  work_dir              gets plink-format files for the build's association check

Every random draw comes from numpy's legacy RandomState(SEED), whose streams numpy keeps frozen
across versions, in the fixed order documented in PROVENANCE.md. Floats are written with fixed
decimals so the CSV is byte-stable.
"""
import csv
import math
import sys

import numpy as np

SEED = 20261202
SUPERPOPS = ["AFR", "AMR", "EAS", "EUR", "SAS"]
N_PCS = 10

# Causal single variants: key -> (variant ID = chr:pos:ref:alt, effect allele = ALT, gene, region, rsID)
VARIANTS = {
    "APOE_e4": ("chr19:44908684:T:C", "APOE", "R5", "rs429358"),
    "APOE_e2": ("chr19:44908822:C:T", "APOE", "R5", "rs7412"),
    "TCF7L2": ("chr10:112998590:C:T", "TCF7L2", "R3", "rs7903146"),
    "PNPLA3": ("chr22:43928847:C:G", "PNPLA3", "R7", "rs738409"),
    "APOL1_G1": ("chr22:36265860:A:G", "APOL1", "R6", "rs73885319"),
}

# Planted effects. Genetic terms are per ALT allele. Scales: y_quant in phenotype units (noise SD 1);
# binary traits on the liability scale (noise SD 1, top PREVALENCE of the liability = case);
# survival as log hazard ratio in a Weibull proportional-hazards model.
Y_QUANT = {"APOE_e4": 0.8, "PNPLA3": 0.35, "APOL1_G1": 1.0, "LDLR_burden": 1.5,
           "AGE_per_year": 0.02, "FEMALE": 0.25, "exp_cont_z": 0.3, "PC1_z": 0.4}
Y_BINARY = {"TCF7L2": 0.7, "APOE_e4": 0.4, "exp_bin": 0.6, "AGE_per_year": 0.03, "MALE": 0.3}
Y_BINARY_FEMALE = {"APOE_e2": 1.2, "AGE_per_year": 0.03}
SURV = {"PNPLA3": 0.6, "APOE_e4": 0.5, "AGE_per_year": 0.03}
PREVALENCE = 0.30
WEIBULL_SHAPE = 1.5
BASELINE_MEDIAN_YEARS = 10.0
ADMIN_CENSOR_YEARS = 12.0
CENSOR_UNIFORM_YEARS = (1.0, 15.0)
EXP_BIN_P = 0.30
EXP_BIN_MISSING = 25  # exp_bin set to NA for this many samples (the true value still drives y_binary)
AGE_RANGE = (20.0, 80.0)
AGE_CENTER = 50.0


def read_tsv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def read_ws(path):
    with open(path) as fh:
        header = fh.readline().split()
        return header, [line.split() for line in fh if line.strip()]


def zscore(x):
    return (x - x.mean()) / x.std()


def top_fraction(liab, frac):
    """1 for the top `frac` of liab (ties broken by index), else 0. Deterministic."""
    n_cases = int(round(frac * len(liab)))
    order = np.lexsort((np.arange(len(liab)), -liab))
    y = np.zeros(len(liab), dtype=int)
    y[order[:n_cases]] = 1
    return y


def fmt(x, nd):
    s = f"{x:.{nd}f}"
    return "0." + "0" * nd if s == "-0." + "0" * nd else s


def main(samples_tsv, eigenvec, raw, ldlr_ids_txt, out_dir, work_dir):
    samples = read_tsv(samples_tsv)
    iids = [r["sample"] for r in samples]
    n = len(iids)
    superpop = np.array([r["superpopulation"] for r in samples])
    female = np.array([1 if r["sex"] == "female" else 0 for r in samples])
    if set(r["sex"] for r in samples) != {"female", "male"}:
        sys.exit("unexpected sex values")

    # ---- PCs (sign fixed so each PC has a positive third moment) ----
    hdr, rows = read_ws(eigenvec)
    if [r[1] for r in rows] != iids:
        sys.exit("eigenvec sample order differs from samples.tsv")
    pcs = np.array([[float(v) for v in r[2:2 + N_PCS]] for r in rows])
    for j in range(N_PCS):
        if np.sum(pcs[:, j] ** 3) < 0:
            pcs[:, j] = -pcs[:, j]

    # ---- genotypes (ALT counts) ----
    hdr, rows = read_ws(raw)
    if [r[1] for r in rows] != iids:
        sys.exit("raw sample order differs from samples.tsv")
    geno = {}
    for j, col in enumerate(hdr[6:], start=6):
        vid, counted = col.rsplit("_", 1)
        ref, alt = vid.split(":")[2:4]
        g = [r[j] for r in rows]
        if "NA" in g:
            sys.exit(f"missing genotype in {vid}")
        g = np.array([int(v) for v in g])
        # plink2 --export A may count REF or ALT (version/flag dependent): always store ALT counts
        if counted == ref and counted != alt:
            g = 2 - g
        elif counted != alt:
            sys.exit(f"cannot tell the counted allele of {col}")
        geno[vid] = g
    with open(ldlr_ids_txt) as fh:
        ldlr_ids = [line.strip() for line in fh if line.strip()]
    if not ldlr_ids:
        sys.exit("no LDLR burden variants")
    G = {k: geno[v[0]] for k, v in VARIANTS.items()}
    G["LDLR_burden"] = sum(geno[v] for v in ldlr_ids)

    # ---- random draws: fixed order, one RandomState ----
    rs = np.random.RandomState(SEED)
    age = rs.uniform(AGE_RANGE[0], AGE_RANGE[1], n)
    exp_cont = rs.normal(0.0, 1.0, n)
    exp_bin_true = (rs.uniform(0.0, 1.0, n) < EXP_BIN_P).astype(int)
    exp_bin_na = rs.choice(n, EXP_BIN_MISSING, replace=False)
    e_quant = rs.normal(0.0, 1.0, n)
    e_quant_null = rs.normal(0.0, 1.0, n)
    e_bin = rs.normal(0.0, 1.0, n)
    e_bin_f = rs.normal(0.0, 1.0, n)
    u_surv = rs.uniform(0.0, 1.0, n)
    u_cens = rs.uniform(CENSOR_UNIFORM_YEARS[0], CENSOR_UNIFORM_YEARS[1], n)

    age = np.round(age, 1)  # the written value is the value used
    agec = age - AGE_CENTER
    exp_cont = np.round(exp_cont, 4)
    pc1z = zscore(pcs[:, 0])

    # ---- y_quant ----
    q = Y_QUANT
    comp = {
        "genetic": q["APOE_e4"] * G["APOE_e4"] + q["PNPLA3"] * G["PNPLA3"]
        + q["APOL1_G1"] * G["APOL1_G1"] + q["LDLR_burden"] * G["LDLR_burden"],
        "covariates": q["AGE_per_year"] * agec + q["FEMALE"] * female + q["PC1_z"] * pc1z,
        "exposure": q["exp_cont_z"] * zscore(exp_cont),
        "noise": e_quant,
    }
    y_quant = sum(comp.values())
    y_quant_null = e_quant_null

    # ---- y_binary (liability threshold, all samples) ----
    b = Y_BINARY
    liab = (b["TCF7L2"] * G["TCF7L2"] + b["APOE_e4"] * G["APOE_e4"] + b["exp_bin"] * exp_bin_true
            + b["AGE_per_year"] * agec + b["MALE"] * (1 - female) + e_bin)
    y_binary = top_fraction(liab, PREVALENCE)

    # ---- y_binary_female (females only; NA for males) ----
    bf = Y_BINARY_FEMALE
    liab_f = bf["APOE_e2"] * G["APOE_e2"] + bf["AGE_per_year"] * agec + e_bin_f
    fidx = np.flatnonzero(female == 1)
    y_bf = np.full(n, -1)
    y_bf[fidx] = top_fraction(liab_f[fidx], PREVALENCE)

    # ---- survival: Weibull PH, S(t) = exp(-lam * t^k * exp(eta)) ----
    s = SURV
    eta = s["PNPLA3"] * G["PNPLA3"] + s["APOE_e4"] * G["APOE_e4"] + s["AGE_per_year"] * agec
    lam = math.log(2.0) / BASELINE_MEDIAN_YEARS ** WEIBULL_SHAPE
    t_event = (-np.log(u_surv) / (lam * np.exp(eta))) ** (1.0 / WEIBULL_SHAPE)
    t_cens = np.minimum(u_cens, ADMIN_CENSOR_YEARS)
    surv_event = (t_event <= t_cens).astype(int)
    surv_days = np.maximum(1, np.ceil(np.minimum(t_event, t_cens) * 365.25)).astype(int)

    exp_bin_obs = exp_bin_true.astype(object)
    exp_bin_obs[exp_bin_na] = "NA"

    # ---- write the phenotype/covariate CSV ----
    pc_cols = [f"PC{i}" for i in range(1, N_PCS + 1)]
    cols = (["IID", "SEX", "AGE"] + pc_cols
            + ["y_quant", "y_quant_null", "y_binary", "y_binary_female", "surv_event", "surv_time_days",
               "exp_bin", "exp_cont"])
    with open(f"{out_dir}/core_sim_pheno_covar.csv", "w", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(cols)
        for i in range(n):
            w.writerow([iids[i], 2 if female[i] else 1, fmt(age[i], 1)]
                       + [fmt(v, 6) for v in pcs[i]]
                       + [fmt(y_quant[i], 4), fmt(y_quant_null[i], 4), y_binary[i],
                          "NA" if y_bf[i] < 0 else y_bf[i], surv_event[i], surv_days[i],
                          exp_bin_obs[i], fmt(exp_cont[i], 4)])

    with open(f"{out_dir}/sex_specific_phenos.txt", "w") as fh:
        fh.write("y_binary_female\n")

    write_columns(out_dir)
    write_truth(out_dir, geno, ldlr_ids, superpop)
    write_summary(work_dir, comp, y_quant, y_binary, y_bf, surv_event, surv_days, exp_bin_obs)

    # ---- plink-format files for the build's association check ----
    with open(f"{work_dir}/check.pheno", "w") as fh:
        fh.write("#FID\tIID\ty_quant\ty_quant_null\ty_binary\ty_binary_female\n")
        for i in range(n):
            bf_val = "NA" if y_bf[i] < 0 else str(y_bf[i] + 1)
            fh.write(f"{iids[i]}\t{iids[i]}\t{fmt(y_quant[i], 4)}\t{fmt(y_quant_null[i], 4)}"
                     f"\t{y_binary[i] + 1}\t{bf_val}\n")
    with open(f"{work_dir}/check.covar", "w") as fh:
        fh.write("#FID\tIID\tAGE\tFEMALE\t" + "\t".join(pc_cols[:4]) + "\n")
        for i in range(n):
            fh.write(f"{iids[i]}\t{iids[i]}\t{fmt(age[i], 1)}\t{female[i]}\t"
                     + "\t".join(fmt(v, 6) for v in pcs[i, :4]) + "\n")
    with open(f"{work_dir}/check.burden.tsv", "w") as fh:
        # OLS of y_quant on the LDLR burden count + the same covariates, done here (plink has no burden test)
        X = np.column_stack([np.ones(n), G["LDLR_burden"], age, female, pcs[:, :4]])
        beta, _, _, _ = np.linalg.lstsq(X, y_quant, rcond=None)
        resid = y_quant - X @ beta
        sigma2 = resid @ resid / (n - X.shape[1])
        se = math.sqrt(sigma2 * np.linalg.inv(X.T @ X)[1, 1])
        z = beta[1] / se
        p = math.erfc(abs(z) / math.sqrt(2.0))
        carriers = int(np.sum(G["LDLR_burden"] > 0))
        fh.write(f"check.y_quant.LDLR_burden.carriers\t{carriers}\n")
        fh.write(f"check.y_quant.LDLR_burden.beta\t{beta[1]:.3f}\n")
        fh.write(f"check.y_quant.LDLR_burden.p\t{p:.2e}\n")


def write_columns(out_dir):
    rows = [
        ("IID", "id", "", "1000 Genomes sample ID (= IID/FID in the core genotype fixture)"),
        ("SEX", "covariate", "categorical", "1 = male, 2 = female (from samples.tsv; same coding as the .psam)"),
        ("AGE", "covariate", "continuous", "Simulated age in years, Uniform(20, 80), 1 decimal"),
    ]
    rows += [(f"PC{i}", "covariate", "continuous",
              f"Genetic PC{i}: plink2 --pca on chr22 backbone SNPs (MAF >= 0.05, LD-pruned), all 500 samples")
             for i in range(1, N_PCS + 1)]
    rows += [
        ("y_quant", "phenotype", "quantitative",
         "APOE e4 + PNPLA3 I148M + APOL1 G1 (AFR-only) + rare LDLR burden + AGE + SEX + exp_cont + PC1 (stratification) + N(0,1); see truth.tsv"),
        ("y_quant_null", "phenotype", "quantitative", "N(0,1) noise only: no genetic effect (calibration / QQ check)"),
        ("y_binary", "phenotype", "binary", "0/1; liability = TCF7L2 rs7903146 + APOE e4 + exp_bin + AGE + SEX + N(0,1); top 30% = case (150 cases)"),
        ("y_binary_female", "phenotype", "binary",
         "0/1 for females, NA for males (sex-specific; listed in sex_specific_phenos.txt); liability = APOE rs7412 + AGE + N(0,1); top 30% of females = case"),
        ("surv_event", "phenotype", "survival event", "1 = event observed, 0 = censored; Weibull PH with PNPLA3 + APOE e4 + AGE"),
        ("surv_time_days", "phenotype", "survival time", "Days to event or censoring (integer >= 1); censoring Uniform(1, 15) years, administrative at 12 years"),
        ("exp_bin", "exposure", "binary", "0/1 exposure, P(1) = 0.3; NA for 25 samples (true value still drives y_binary)"),
        ("exp_cont", "exposure", "continuous", "N(0,1) exposure, 4 decimals; drives y_quant"),
    ]
    with open(f"{out_dir}/core_sim_pheno_covar.columns.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["column", "role", "type", "description"])
        w.writerows(rows)


def write_truth(out_dir, geno, ldlr_ids, superpop):
    def freqs(g):
        out = [fmt(g.mean() / 2, 4)]
        out += [fmt(g[superpop == a].mean() / 2, 4) for a in SUPERPOPS]
        return out + [str(int(g.sum()))]

    traits = [("y_quant", Y_QUANT, "phenotype units per allele (noise SD 1)"),
              ("y_binary", Y_BINARY, "liability per allele (noise SD 1; top 30% = case)"),
              ("y_binary_female", Y_BINARY_FEMALE, "liability per allele (noise SD 1; top 30% of females = case)"),
              ("surv", SURV, "log hazard ratio per allele (Weibull PH)")]
    header = ["trait", "term", "term_type", "variant_id", "rsid", "gene", "region", "effect_allele",
              "effect", "scale", "eaf_all", "eaf_AFR", "eaf_AMR", "eaf_EAS", "eaf_EUR", "eaf_SAS",
              "effect_allele_count", "note"]
    na7 = ["NA"] * 7
    rows = []
    for trait, eff, scale in traits:
        for term, beta in eff.items():
            if term in VARIANTS:
                vid, gene, region, rsid = VARIANTS[term]
                rows.append([trait, term, "variant", vid, rsid, gene, region, vid.split(":")[3],
                             fmt(beta, 3), scale] + freqs(geno[vid]) + [""])
            elif term == "LDLR_burden":
                for vid in ldlr_ids:
                    rows.append([trait, term, "burden_variant", vid, "NA", "LDLR", "R4", vid.split(":")[3],
                                 fmt(beta, 3), scale + "; every rare LDLR variant has the same effect"]
                                + freqs(geno[vid])
                                + ["rare (MAF < 1%) variant in the Ensembl 113 canonical LDLR CDS +/- 10 bp"])
            else:
                kind = "exposure" if term.startswith("exp_") else "covariate"
                unit = {"AGE_per_year": "per year of AGE - 50", "FEMALE": "female vs male",
                        "MALE": "male vs female", "PC1_z": "per SD of PC1",
                        "exp_cont_z": "per SD of exp_cont", "exp_bin": "exposed vs not"}[term]
                rows.append([trait, term, kind, "NA", "NA", "NA", "NA", "NA", fmt(beta, 3), unit]
                            + na7 + [""])
    params = [("y_binary", "prevalence", fmt(PREVALENCE, 2), "fraction of cases (all samples)"),
              ("y_binary_female", "prevalence", fmt(PREVALENCE, 2), "fraction of cases among females"),
              ("surv", "weibull_shape", fmt(WEIBULL_SHAPE, 2), "Weibull shape k"),
              ("surv", "baseline_median_years", fmt(BASELINE_MEDIAN_YEARS, 1), "median event time at eta = 0"),
              ("surv", "admin_censor_years", fmt(ADMIN_CENSOR_YEARS, 1), "administrative censoring"),
              ("all", "seed", str(SEED), "numpy RandomState seed")]
    for trait, term, val, note in params:
        rows.append([trait, term, "parameter", "NA", "NA", "NA", "NA", "NA", val, note] + na7 + [""])
    with open(f"{out_dir}/truth.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(header)
        w.writerows(rows)


def write_summary(work_dir, comp, y_quant, y_binary, y_bf, surv_event, surv_days, exp_bin_obs):
    total = np.var(y_quant)
    with open(f"{work_dir}/summary.tsv", "w") as fh:
        for k, v in comp.items():
            fh.write(f"y_quant.variance_fraction.{k}\t{np.var(v) / total:.3f}\n")
        fh.write(f"y_binary.cases\t{int(y_binary.sum())}\n")
        fh.write(f"y_binary.controls\t{int((y_binary == 0).sum())}\n")
        fh.write(f"y_binary_female.cases\t{int((y_bf == 1).sum())}\n")
        fh.write(f"y_binary_female.controls\t{int((y_bf == 0).sum())}\n")
        fh.write(f"y_binary_female.missing\t{int((y_bf < 0).sum())}\n")
        fh.write(f"surv.events\t{int(surv_event.sum())}\n")
        fh.write(f"surv.median_time_days\t{int(np.median(surv_days))}\n")
        fh.write(f"exp_bin.exposed\t{int(sum(1 for v in exp_bin_obs if v == 1))}\n")
        fh.write(f"exp_bin.missing\t{int(sum(1 for v in exp_bin_obs if v == 'NA'))}\n")


if __name__ == "__main__":
    if len(sys.argv) != 7:
        sys.exit(__doc__)
    main(*sys.argv[1:])
