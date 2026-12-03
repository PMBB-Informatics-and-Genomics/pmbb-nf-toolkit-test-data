#!/usr/bin/env python3
"""Expand the phenotyping pipeline's sex-specific restriction YAMLs into plain code lists.

The phenotyping repo's community/sex_specific/<vocab>.yaml files hold `restrictions:` blocks
whose keys are fnmatch globs ("CA_106*", "61[4-9]*", "O*"). The SAIGE family and Plink_2.0_GWAS
pipelines need a plain newline-separated list (`sex_specific_pheno_file`). This script expands
every key against the full code set of its vocabulary and writes, per vocabulary:

  sex_specific_<vocab>.pheno_list.txt   every sex-specific code, one per line (sorted, C locale)
  sex_specific_<vocab>.codes.tsv        code, sex (female/male), yaml_key that matched

Usage:
  make_lists.py <out_dir> <yaml_dir> <phecodeX_R_sex.csv> <sex_restriction.RData>
                <icd10cm_order_2025.txt> <CMS32_DESC_LONG_DX.txt>

Checks (the build fails if any is false): every key matches at least one code; no code is both
female and male; the phecode counts match the numbers stated in the YAML headers.
"""
import csv
import fnmatch
import sys
from pathlib import Path

import pyreadr
import yaml

SEX_LEVEL = {"0": "female", "1": "male"}
# Counts stated in the YAML header comments (female, male), after removing breast codes.
EXPECTED = {"phecodeX": (241, 64), "phecode12": (110, 33)}


def dot(code: str, at: int) -> str:
    return code if len(code) <= at else f"{code[:at]}.{code[at:]}"


def phecodex_codes(path: Path) -> set:
    with path.open(newline="") as fh:
        return {row["phecode"] for row in csv.DictReader(fh)}


def phecode12_codes(path: Path) -> set:
    frame = next(iter(pyreadr.read_r(str(path)).values()))
    return set(frame["phecode"].astype(str))


def icd10cm_codes(path: Path) -> set:
    # CMS order file: fixed width; columns 7-13 hold the undotted code. Includes header
    # (non-billable) codes, so category codes such as N70 are in the set too.
    codes = set()
    with path.open(encoding="latin-1") as fh:
        for line in fh:
            code = line[6:13].strip()
            if code:
                codes.add(dot(code, 3))
    return codes


def icd9cm_codes(path: Path) -> set:
    # CMS v32 long descriptions: "<code> <description>", billable codes only, undotted.
    # E codes are dotted after 4 characters, all others after 3. Parent codes (3-character
    # categories and 4-character subcategories) are added so header codes are covered too.
    codes = set()
    with path.open(encoding="latin-1") as fh:
        for line in fh:
            raw = line.split(" ", 1)[0].strip()
            if not raw:
                continue
            at = 4 if raw.startswith("E") else 3
            for n in range(at, len(raw) + 1):
                codes.add(dot(raw[:n], at))
    return codes


def expand(vocab: str, yaml_path: Path, universe: set):
    doc = yaml.safe_load(yaml_path.read_text())
    restrictions = doc["restrictions"]
    sex_of, key_of = {}, {}
    for key, rule in restrictions.items():
        if rule.get("covariate") != "SEX" or str(rule.get("level")) not in SEX_LEVEL:
            sys.exit(f"{yaml_path.name}: unexpected rule for {key}: {rule}")
        sex = SEX_LEVEL[str(rule["level"])]
        hits = [c for c in universe if fnmatch.fnmatchcase(c, key)]
        if not hits:
            sys.exit(f"{yaml_path.name}: key {key!r} matches no {vocab} code")
        for code in hits:
            if sex_of.get(code, sex) != sex:
                sys.exit(f"{yaml_path.name}: {code} is both female and male")
            sex_of[code] = sex
            key_of.setdefault(code, key)
    return sex_of, key_of


def main(argv):
    if len(argv) != 6:
        sys.exit(__doc__)
    out, yaml_dir = Path(argv[0]), Path(argv[1])
    universes = {
        "phecodeX": phecodex_codes(Path(argv[2])),
        "phecode12": phecode12_codes(Path(argv[3])),
        "icd10": icd10cm_codes(Path(argv[4])),
        "icd9": icd9cm_codes(Path(argv[5])),
    }
    for vocab, universe in universes.items():
        sex_of, key_of = expand(vocab, yaml_dir / f"{vocab}.yaml", universe)
        codes = sorted(sex_of)
        n_f = sum(sex_of[c] == "female" for c in codes)
        n_m = len(codes) - n_f
        if vocab in EXPECTED and (n_f, n_m) != EXPECTED[vocab]:
            sys.exit(f"{vocab}: {n_f} female / {n_m} male codes, YAML header says {EXPECTED[vocab]}")
        (out / f"sex_specific_{vocab}.pheno_list.txt").write_text("".join(f"{c}\n" for c in codes))
        with (out / f"sex_specific_{vocab}.codes.tsv").open("w") as fh:
            fh.write("code\tsex\tyaml_key\n")
            for c in codes:
                fh.write(f"{c}\t{sex_of[c]}\t{key_of[c]}\n")
        print(f"{vocab}: {len(universe)} codes in vocabulary, {n_f} female + {n_m} male sex-specific",
              file=sys.stderr)


if __name__ == "__main__":
    main(sys.argv[1:])
