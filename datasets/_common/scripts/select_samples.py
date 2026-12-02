#!/usr/bin/env python3
"""Pick the shared 1000G 30x sample set: 100 unrelated samples per superpopulation,
50 male + 50 female, chosen by a seeded hash ranking (no RNG library, so the
choice does not depend on numpy/python versions).

usage: select_samples.py <3202_ped_population.txt> <phase3_2504.panel> <seed> <out.tsv>
"""
import hashlib
import sys

PER_SEX = 50
SUPERPOPS = ["AFR", "AMR", "EAS", "EUR", "SAS"]
SEX = {"1": "male", "2": "female"}


def main(ped_path, panel_path, seed, out_path):
    # Unrelated set: the 2504 phase-3 samples (unrelated by design).
    with open(panel_path) as fh:
        next(fh)
        unrelated = {line.split("\t")[0] for line in fh if line.strip()}
    if len(unrelated) != 2504:
        sys.exit(f"expected 2504 unrelated samples, got {len(unrelated)}")

    rows = {}
    with open(ped_path) as fh:
        header = fh.readline().split()
        if header != ["FamilyID", "SampleID", "FatherID", "MotherID", "Sex",
                      "Population", "Superpopulation"]:
            sys.exit(f"unexpected ped header: {header}")
        for line in fh:
            fam, sid, father, mother, sex, pop, spop = line.split()
            rows[sid] = (father, mother, sex, pop, spop)

    missing = unrelated - rows.keys()
    if missing:
        sys.exit(f"{len(missing)} unrelated samples missing from the 3202 ped")

    # Defensive: drop anyone whose parent is also in the unrelated set.
    candidates = [s for s in unrelated
                  if rows[s][0] not in unrelated and rows[s][1] not in unrelated]

    def rank(s):
        return hashlib.sha256(f"{seed}:{s}".encode()).hexdigest()

    chosen = []
    for spop in SUPERPOPS:
        for sex in ("1", "2"):
            pool = sorted((s for s in candidates
                           if rows[s][4] == spop and rows[s][2] == sex), key=rank)
            if len(pool) < PER_SEX:
                sys.exit(f"{spop} sex {sex}: only {len(pool)} candidates")
            chosen.extend(pool[:PER_SEX])

    chosen.sort(key=lambda s: (rows[s][4], rows[s][3], s))
    with open(out_path, "w") as out:
        out.write("sample\tpopulation\tsuperpopulation\tsex\n")
        for s in chosen:
            out.write(f"{s}\t{rows[s][3]}\t{rows[s][4]}\t{SEX[rows[s][2]]}\n")


if __name__ == "__main__":
    if len(sys.argv) != 5:
        sys.exit(__doc__)
    main(*sys.argv[1:])
