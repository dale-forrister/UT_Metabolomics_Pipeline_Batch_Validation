#!/usr/bin/env python3
"""
Add a theoretical m/z (from molecular formula + adduct) to the standards truth table.
Run once; a backup of the original table is written next to it.

    python3 add_theoretical_mz.py standards_truth_table.csv

Adds columns:
  theoretical_mz         monoisotopic m/z of the ion
  library_ppm_error      (precursor_mz - theoretical_mz) / theoretical_mz * 1e6
"""
import csv, re, shutil, sys

MONO = {"C": 12.0, "H": 1.00782503207, "N": 14.0030740048, "O": 15.99491461956,
        "S": 31.97207100, "P": 30.97376163, "Na": 22.9897692809, "K": 38.96370668,
        "Ca": 39.96259098, "Fe": 55.9349375, "Cl": 34.96885268}
ELECTRON = 0.00054857990946

# lariciresinol has no library spectrum in the original table; its main ion (m/z 219.10)
# is the in-source fragment added to the V2 library as [M-C7H10O3+H]+
FILL = {"Lariciresinol": {"formula": "C20H24O6", "adduct": "[M-C7H10O3+H]+"}}


def formula_mass(f):
    mass = 0.0
    for el, n in re.findall(r"([A-Z][a-z]?)(\d*)", f):
        mass += MONO[el] * (int(n) if n else 1)
    return mass


def ion_mz(formula, adduct):
    m = re.fullmatch(r"\[(\d*)M(.*)\](\d*)([+-])", adduct.strip())
    if not m:
        raise ValueError(f"cannot parse adduct {adduct!r}")
    n_m, terms, z, sign = m.groups()
    n_m, z = int(n_m or 1), int(z or 1)
    mass = n_m * formula_mass(formula)
    has_e = False
    for s, k, x in re.findall(r"([+-])(\d*)(e|[A-Z][A-Za-z0-9]*)", terms):
        k = int(k or 1) * (1 if s == "+" else -1)
        if x == "e":
            mass += k * ELECTRON; has_e = True
        else:
            mass += k * formula_mass(x)
    if not has_e:                       # charge carried by removed / added electrons
        mass += (-z if sign == "+" else z) * ELECTRON
    return mass / z


def main(path):
    rows = list(csv.DictReader(open(path, newline="")))
    fields = list(rows[0].keys())
    backup = path.replace(".csv", "_original.csv")
    shutil.copyfile(path, backup)
    for r in rows:
        for k, v in FILL.get(r["compound"], {}).items():
            r[k] = v
        mz = ion_mz(r["formula"], r["adduct"])
        r["theoretical_mz"] = f"{mz:.6f}"
        r["library_ppm_error"] = f"{(float(r['precursor_mz']) - mz) / mz * 1e6:.2f}"
    for c in ("theoretical_mz", "library_ppm_error"):
        if c not in fields:
            fields.append(c)
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader(); w.writerows(rows)
    worst = max(rows, key=lambda r: abs(float(r["library_ppm_error"])))
    print(f"{len(rows)} rows updated in {path} (backup: {backup})")
    print(f"largest library ppm error: {worst['compound']} {worst['adduct']} {worst['library_ppm_error']} ppm")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "standards_truth_table.csv")
