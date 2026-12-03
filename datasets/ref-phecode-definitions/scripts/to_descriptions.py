#!/usr/bin/env python3
"""Turn a phecode definition file into the pipelines' pheno descriptions table.

Output columns: PHENO,DESCRIPTION,CATEGORY (the `pheno_descriptions_file` of the SAIGE family
PheWAS pipelines and the PheWAS meta-analysis), rows in input order.

Usage:
  to_descriptions.py <input> <output.csv> [<pheno prefix>]

<input> is one of:
  phecodeX_R_labels.csv  (github.com/PheWAS/PhecodeX)  phenotype, description, group
  pheinfo.rda            (github.com/PheWAS/PheWAS, data/)  phecode 1.2: phecode, description, group
The optional prefix is prepended to every PHENO, to match phenotype columns named e.g. phe_008.
"""
import csv
import sys
from pathlib import Path


def rows_from(path: Path):
    if path.suffix.lower() in (".rda", ".rdata"):
        import pyreadr  # only needed for the PheWAS R package file

        frame = next(iter(pyreadr.read_r(str(path)).values()))
        need = {"phecode", "description", "group"}
        if not need <= set(frame.columns):
            sys.exit(f"{path.name}: expected columns {sorted(need)}, found {list(frame.columns)}")
        for code, desc, group in zip(frame["phecode"], frame["description"], frame["group"]):
            yield str(code), str(desc), str(group)
        return
    with path.open(newline="", encoding="utf-8") as fh:
        reader = csv.DictReader(fh)
        need = {"phenotype", "description", "group"}
        if not need <= set(reader.fieldnames or []):
            sys.exit(f"{path.name}: expected columns {sorted(need)}, found {reader.fieldnames}")
        for row in reader:
            yield row["phenotype"], row["description"], row["group"]


def main(argv):
    if len(argv) not in (2, 3):
        sys.exit(__doc__)
    src, dst = Path(argv[0]), Path(argv[1])
    prefix = argv[2] if len(argv) == 3 else ""
    seen = set()
    with dst.open("w", newline="") as fh:
        writer = csv.writer(fh, lineterminator="\n")
        writer.writerow(["PHENO", "DESCRIPTION", "CATEGORY"])
        for code, desc, group in rows_from(src):
            pheno = f"{prefix}{code}"
            if pheno in seen:
                sys.exit(f"duplicate phecode {code}")
            seen.add(pheno)
            writer.writerow([pheno, desc, group])
    print(f"{dst}: {len(seen)} phecodes", file=sys.stderr)


if __name__ == "__main__":
    main(sys.argv[1:])
