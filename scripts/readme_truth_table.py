#!/usr/bin/env python3
"""Write the truth-list table (config/expected_features.csv) into README.md, between the
markers <!-- truth-table start --> and <!-- truth-table end -->. Run after editing the CSV:
    python3 scripts/readme_truth_table.py
"""
import csv
from collections import defaultdict

rows = list(csv.DictReader(open("config/expected_features.csv")))
by = defaultdict(list)
for r in rows:
    by[r["compound"]].append(r)


def height(x):
    try:
        return f"{float(x):.1e}".replace("e+0", "e").replace("e+", "e")
    except ValueError:
        return ""


def ion(r):
    s = f"{r['ion']} {r['pct_injections']}%"
    return s if r["keep"] == "TRUE" else f"~~{s}~~"


def secondary(r):
    s = f"{float(r['rt']):.2f} ({float(r['offset']):+.2f}, {r['pct_injections']}%)"
    if r["keep"] != "TRUE":
        return f"~~{s}~~"
    tag = ""
    if r["note"].startswith("is standard"):
        tag = " = " + r["note"].split(":")[0].replace("is standard ", "").replace("_", " ") + " (isomer)"
    elif r["note"].startswith("added by hand"):
        tag = " (added by hand)"
    return f"**{s}**{tag}"


out = ["| Standard | Cocktail | Main ion: m/z, RT (% injections, mean height) | [M+H]+ (if not main) | Other adducts in the library (% injections) | Secondary peaks at the main-ion m/z: RT (offset, %) |",
       "|---|---|---|---|---|---|"]
for c, rs in by.items():
    m = next(r for r in rs if r["feature_type"] == "main ion")
    mh = [r for r in rs if r["feature_type"] == "[M+H]+"]
    ad = [r for r in rs if r["feature_type"] == "adduct"]
    sp = [r for r in rs if r["feature_type"] == "secondary peak"]
    mh_txt = ion(mh[0]).replace("[M+H]+ ", "") if mh else ("(main)" if m["ion"] == "[M+H]+" else "—")
    out.append(f"| {c.replace('_', ' ')} | {m['cocktail']} | {m['ion']} {float(m['mz']):.4f}, {float(m['rt']):.2f} min "
               f"({m['pct_injections']}%, {height(m['mean_height'])}) | {mh_txt} | {'; '.join(map(ion, ad)) or '—'} | "
               f"{'; '.join(map(secondary, sp)) or '—'} |")

readme = open("README.md").read()
a, b = "<!-- truth-table start -->", "<!-- truth-table end -->"
i, j = readme.index(a) + len(a), readme.index(b)
open("README.md", "w").write(readme[:i] + "\n" + "\n".join(out) + "\n" + readme[j:])
print(f"{len(by)} standards, {sum(r['keep'] == 'TRUE' for r in rows)} kept features -> README.md")
