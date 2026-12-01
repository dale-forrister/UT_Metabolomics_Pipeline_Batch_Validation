#!/usr/bin/env python3
"""
annotation_thresholds.py
How strict are the spectral library search thresholds (minimum cosine, minimum matched signals)?
Uses mzmine's own outputs from runs with the thresholds opened (cosine 0, 1 matched signal):
the feature table (best library match per row: cosine and matched signals) and the annotation
table (every library match per row: cosine).

Every library match is classified against the truth list (config/expected_features.csv,
keep == TRUE) by the row's m/z (5 ppm) and RT (--rt-win min):
  correct       the row is an expected ion of the compound, and the match is to that compound
                and ion type
  same compound the row is an expected ion of the compound, but the matched spectrum is another
                ion type of the same compound (e.g. [M+H]+ row matched to the [M+Na]+ spectrum)
  wrong         the row is an expected ion of a different compound, or the match is at an RT
                more than --rt-win from where the matched compound elutes
  unlisted      the row is at the matched compound's RT but is not in the truth list (e.g. an
                ion type the truth list does not include)

Usage:
  python3 scripts/annotation_thresholds.py <run_dir> [<run_dir> ...] --out <dir>
"""
import argparse, csv, json, os, re, statistics, collections

ap = argparse.ArgumentParser()
ap.add_argument("runs", nargs="+")
ap.add_argument("--out", required=True)
ap.add_argument("--truth", default="config/expected_features.csv")
ap.add_argument("--library", default="libraries/UT_Austin_in_house_V3_mixRT_20261118.json")
ap.add_argument("--ppm", type=float, default=5.0)
ap.add_argument("--rt-win", type=float, default=0.2)
a = ap.parse_args()
os.makedirs(a.out, exist_ok=True)
csv.field_size_limit(10**9)


def norm(ion):  # [M+H-H2O]+ == [M-H2O+H]+
    m = re.match(r"\[(\d*)M(.*)\](\d*[+-])", (ion or "").strip())
    return f"[{m.group(1)}M{''.join(sorted(re.findall(r'[+-][^+-]+', m.group(2))))}]{m.group(3)}" if m else ion


CHIM = " (Chimeric precursor selection)"
lib = [json.loads(l) for l in open(a.library) if l.strip()]
lib_ions = {(e["compound_name"].replace(CHIM, ""), norm(e["adduct"])) for e in lib}
lib_rt = {e["compound_name"].replace(CHIM, ""): e["rt"] for e in lib}

truth = [r for r in csv.DictReader(open(a.truth)) if r["keep"].upper() == "TRUE"]
for t in truth:
    t["mz"], t["rt"] = float(t["mz"]), float(t["rt"])
    t["ionn"] = norm(t["ion"])
    t["in_v3"] = (t["compound"], t["ionn"]) in lib_ions


def expected_at(mz, rt):
    return [t for t in truth if abs(mz - t["mz"]) <= t["mz"] * a.ppm * 1e-6 and abs(rt - t["rt"]) <= a.rt_win]


def load(run):
    name = os.path.basename(run.rstrip("/"))
    ft = os.path.join(run, f"{name}_full_feature_table.csv")
    an = os.path.join(run, f"{name}_annotations.csv")
    rows = {}
    with open(ft) as fh:
        r = csv.reader(fh); h = next(r); ix = {c: i for i, c in enumerate(h)}
        for x in r:
            rows[x[ix["id"]]] = dict(mz=float(x[ix["mz"]]), rt=float(x[ix["rt"]]),
                                     top=x[ix["spectral_db_matches:compound_name"]],
                                     top_ion=x[ix["spectral_db_matches:ion_adduct"]],
                                     top_cos=x[ix["spectral_db_matches:similarity_score"]],
                                     top_sig=x[ix["spectral_db_matches:n_matching_signals"]])
    matches = []
    for x in csv.DictReader(open(an)):
        if x["method"] != "spectral_library_annotation":
            continue
        row = rows[x["id"]]
        c = x["compound_name"].replace(CHIM, "")
        ion = norm(x["adduct"]); cos = float(x["score"])
        sig = int(row["top_sig"]) if (row["top"].replace(CHIM, "") == c and norm(row["top_ion"]) == ion
                                      and row["top_cos"] and abs(float(row["top_cos"]) - cos) < 1e-3) else None
        exp = expected_at(row["mz"], row["rt"])
        if any(t["compound"] == c and t["ionn"] == ion for t in exp):
            cls = "correct"
        elif any(t["compound"] == c for t in exp):
            cls = "same compound"
        elif exp or abs(row["rt"] - lib_rt.get(c, 1e9)) > a.rt_win:
            cls = "wrong"
        else:
            cls = "unlisted"
        matches.append(dict(run=name, row_id=x["id"], row_mz=round(row["mz"], 5), row_rt=round(row["rt"], 3),
                            compound=c, ion=ion, cosine=cos, signals=sig, chimeric=CHIM in x["compound_name"],
                            row_expected="; ".join(f"{t['compound']} {t['ion']}" for t in exp), cls=cls))
    return name, rows, matches


all_matches, per_ion = [], []
for run in a.runs:
    name, rows, matches = load(run)
    all_matches += matches
    # per expected ion (in the V3 library): rows at its m/z and RT, and their match to its own spectrum
    for t in truth:
        if not t["in_v3"]:
            continue
        own = [m for m in matches if m["cls"] == "correct" and m["compound"] == t["compound"] and m["ion"] == t["ionn"]
               and abs(m["row_mz"] - t["mz"]) <= t["mz"] * a.ppm * 1e-6 and abs(m["row_rt"] - t["rt"]) <= a.rt_win]
        n_rows = len([1 for r in rows.values() if abs(r["mz"] - t["mz"]) <= t["mz"] * a.ppm * 1e-6 and abs(r["rt"] - t["rt"]) <= a.rt_win])
        best = max(own, key=lambda m: m["cosine"]) if own else None
        per_ion.append(dict(run=name, compound=t["compound"], cocktail=t["cocktail"], ion=t["ion"], feature_type=t["feature_type"],
                            mean_height=t["mean_height"], rows_at_ion=n_rows, rows_matched=len({m["row_id"] for m in own}),
                            best_cosine=best["cosine"] if best else "", best_signals=best["signals"] if best and best["signals"] is not None else ""))

with open(os.path.join(a.out, "matches.csv"), "w", newline="") as fh:
    w = csv.DictWriter(fh, list(all_matches[0])); w.writeheader(); w.writerows(all_matches)
with open(os.path.join(a.out, "expected_ions.csv"), "w", newline="") as fh:
    w = csv.DictWriter(fh, list(per_ion[0])); w.writeheader(); w.writerows(per_ion)
print("wrote", os.path.join(a.out, "matches.csv"), "and expected_ions.csv")
