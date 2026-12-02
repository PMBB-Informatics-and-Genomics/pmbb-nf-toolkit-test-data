"""Cohort tables for the 500 core-fixture samples (SYN_COHORT_TABLES, 1000G part).

Usage: python3 -I make_kg_cohorts.py <samples.tsv> <out_dir>

Writes (all in samples.tsv order, LF line endings, no timestamps):
  kg_panel.cohorts.csv            IID + 0/1 cohort columns: ALL, ALL_F, ALL_M, {ANC}_ALL, {ANC}_F, {ANC}_M
  kg_panel.related_samplelist.txt one IID per line, no header: 2 samples per superpopulation (10),
                                  picked by seeded hash. NOT real relatives (the 1000G phase-3 set
                                  is unrelated by design); it only exercises the related_list path.
  kg_panel.random_sample_list.txt "#FID<TAB>IID" header + 400 samples (80 per superpopulation),
                                  picked by seeded hash; for Plink2_Score population_subset_file.

Selection = rank by sha256("<SEED>:<purpose>:<sample>") within each superpopulation, so the
result does not depend on python/numpy versions (same method as datasets/_common samples.tsv).
"""
import csv
import hashlib
import sys

SEED = "nftk-cohort-v1"
SUPERPOPS = ["AFR", "AMR", "EAS", "EUR", "SAS"]
SEX_CODE = {"female": "F", "male": "M"}
N_RELATED_PER_SUPERPOP = 2
N_RANDOM_PER_SUPERPOP = 80


def rank_key(purpose, sample):
    return hashlib.sha256(f"{SEED}:{purpose}:{sample}".encode()).hexdigest()


def pick(rows, purpose, n_per_superpop):
    chosen = set()
    for anc in SUPERPOPS:
        ids = sorted((r["sample"] for r in rows if r["superpopulation"] == anc),
                     key=lambda s: rank_key(purpose, s))
        if len(ids) < n_per_superpop:
            sys.exit(f"too few {anc} samples for {purpose}")
        chosen.update(ids[:n_per_superpop])
    return [r["sample"] for r in rows if r["sample"] in chosen]  # samples.tsv order


def main(samples_tsv, out_dir):
    with open(samples_tsv, newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    if len(rows) != 500 or len({r["sample"] for r in rows}) != 500:
        sys.exit("expected 500 unique samples in samples.tsv")
    for r in rows:
        if r["superpopulation"] not in SUPERPOPS or r["sex"] not in SEX_CODE:
            sys.exit(f"unexpected superpopulation/sex for {r['sample']}")

    cols = ["ALL", "ALL_F", "ALL_M"]
    for anc in SUPERPOPS:
        cols += [f"{anc}_ALL", f"{anc}_F", f"{anc}_M"]
    with open(f"{out_dir}/kg_panel.cohorts.csv", "w", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(["IID"] + cols)
        for r in rows:
            sex, anc = SEX_CODE[r["sex"]], r["superpopulation"]
            member = {"ALL", f"ALL_{sex}", f"{anc}_ALL", f"{anc}_{sex}"}
            w.writerow([r["sample"]] + [1 if c in member else 0 for c in cols])

    related = pick(rows, "related", N_RELATED_PER_SUPERPOP)
    with open(f"{out_dir}/kg_panel.related_samplelist.txt", "w") as fh:
        fh.write("".join(f"{s}\n" for s in related))

    random_ids = pick(rows, "random", N_RANDOM_PER_SUPERPOP)
    with open(f"{out_dir}/kg_panel.random_sample_list.txt", "w") as fh:
        fh.write("#FID\tIID\n" + "".join(f"{s}\t{s}\n" for s in random_ids))


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2])
