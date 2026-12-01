#!/usr/bin/env python3
"""
finalize_library_rt.py
Cleans a library json written by mzmine's batch library generation (one entry per line) and puts
every entry on the mixture (cocktail) gradient.

1. Drops spectra flagged "(Chimeric precursor selection)".
2. Drops spectra taken from the wrong peak: for each compound and source file, the reference peak
   is the compound's main ion (main_adduct in the truth table; [M+H]+ or the most intense entry
   for compounds not in it). In a mixture file the main-ion entry closest to the cocktail RT is
   used. Entries whose feature RT is more than --max-dev min from that reference are dropped.
3. Sets "rt" to the compound's cocktail RT (median RT of its entries in the cocktail-RT library,
   i.e. the feature mean RT across the cocktail injections). Compounds that are not in a cocktail
   get the measured RT of their main-ion peak in their own run (single-run gradient), marked in
   the report.

Usage:
  python3 scripts/finalize_library_rt.py <in_lib.json> <out_lib.json> <report.csv>
      [--cocktail-lib libraries/UT_Austin_in_house_V2_cocktailRT_20261031.json]
      [--truth config/standards_truth_table.csv] [--max-dev 0.15]
"""
import argparse, csv, json, re, statistics

ap = argparse.ArgumentParser()
ap.add_argument("inp"); ap.add_argument("out"); ap.add_argument("report")
ap.add_argument("--cocktail-lib", default="libraries/UT_Austin_in_house_V2_cocktailRT_20261031.json")
ap.add_argument("--truth", default="config/standards_truth_table.csv")
ap.add_argument("--max-dev", type=float, default=0.15)
a = ap.parse_args()

read = lambda f: [json.loads(l) for l in open(f) if l.strip()]
CHIM = " (Chimeric precursor selection)"
name = lambda e: e["compound_name"].replace(CHIM, "")
feat_rt = lambda e: float(re.search(r"_rt([\d.]+)_", e["feature_full_id"]).group(1))
is_mix = lambda e: re.match(r"S[12]_C\d", e["raw_file_name"]) is not None

def norm(ion):  # [M+H-H2O]+ and [M-H2O+H]+ are the same ion
    m = re.match(r"\[(\d*)M(.*)\](\d*[+-])", ion or "")
    return f"[{m.group(1)}M{''.join(sorted(re.findall(r'[+-][^+-]+', m.group(2))))}]{m.group(3)}" if m else ion

lib = read(a.inp)
ck_rt = {}
for e in read(a.cocktail_lib):
    if CHIM not in e["compound_name"]:
        ck_rt.setdefault(e["compound_name"], []).append(e["rt"])
ck_rt = {k: statistics.median(v) for k, v in ck_rt.items()}
main = {r["compound"]: norm(r["adduct"]) for r in csv.DictReader(open(a.truth)) if r["main_adduct"] == "TRUE"}

# reference peak per (compound, file)
ref = {}
for key in {(name(e), e["raw_file_name"]) for e in lib}:
    c, f = key
    es = [e for e in lib if (name(e), e["raw_file_name"]) == key and CHIM not in e["compound_name"]]
    want = main.get(c, "[M+H]+")
    cand = [e for e in es if norm(e["adduct"]) == want] or es
    if is_mix(cand[0]) and c in ck_rt:
        best = min(cand, key=lambda e: abs(feat_rt(e) - ck_rt[c]))
    else:
        best = max(cand, key=lambda e: e["feature_ms1_height"])
    ref[key] = (feat_rt(best), best["adduct"])

kept, rows = [], []
for e in lib:
    c, f = name(e), e["raw_file_name"]
    r_rt, r_ion = ref[(c, f)]
    dev = feat_rt(e) - r_rt
    if CHIM in e["compound_name"]:
        why = "chimeric"
    elif abs(dev) > a.max_dev:
        why = f"peak {dev:+.2f} min from {r_ion}"
    else:
        why = ""
    new_rt = ck_rt.get(c, r_rt)  # not in a cocktail: measured main-ion RT of its own run
    rows.append(dict(compound=c, adduct=e["adduct"], source=f, feature_rt=round(feat_rt(e), 3),
                     ref_rt=round(r_rt, 3), old_rt=round(e["rt"], 3),
                     new_rt=round(new_rt, 3) if not why else "",
                     rt_source="cocktail" if c in ck_rt else "single run (not in a cocktail)",
                     dropped=why))
    if not why:
        e = dict(e); e["rt"] = round(new_rt, 4); kept.append(e)

with open(a.out, "w") as fh:
    for e in kept:
        fh.write(json.dumps(e) + "\n")
with open(a.report, "w", newline="") as fh:
    w = csv.DictWriter(fh, list(rows[0])); w.writeheader(); w.writerows(rows)
print(f"{len(lib)} in, {len(kept)} kept, {len(lib) - len(kept)} dropped -> {a.out}")
