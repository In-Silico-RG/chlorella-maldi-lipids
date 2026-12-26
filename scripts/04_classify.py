#!/usr/bin/env python3
"""
04_classify.py — The released classifier on every candidate formula.

Runs the classifier of the parent project (classifier/predict.py: lipid or not, LIPID MAPS
category and main class with 95 % prediction sets, distance check) on every distinct formula
of data/derived/candidates.csv, then summarises per peak:
  - the printed formula: probability of being a lipid, predicted category, and whether that
    category agrees with the category of the compound named in the thesis;
  - all candidates: how many the classifier calls lipid (and lipid-like), which categories
    they fall into, and the classifier's view of the galactolipid/betaine alternatives.

Usage (needs the parent project):  python3 scripts/04_classify.py --parent=PATH
Output: data/derived/candidates_classified.csv, data/derived/peaks_classified.csv,
        results/04_classify.log
"""
import re
import sys
from pathlib import Path

BASE = Path(__file__).resolve().parent.parent
OPT = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--") and "=" in a)
PARENT = Path(OPT.get("parent", BASE.parent / "lipid-formula-classification")).resolve()
sys.path.insert(0, str(PARENT / "classifier"))
import pandas as pd                       # noqa: E402
from predict import LipidClassifier       # noqa: E402

TAG = OPT.get("tag", "")
PEAKS = BASE / OPT.get("peaks", "data/derived/peaks_checked.csv")
FCOL = OPT.get("formcol", "formula_printed")
NAME_CAT = [(r"^(TG|DG|MG|MGDG|DGDG|SQDG|DGTS)\b", "Glycerolipids"),
            (r"^(PA|PC|PE|PG|PS|PI|LPE|LPC)\b", "Glycerophospholipids"),
            (r"^Cer\b", "Sphingolipids")]


def name_category(name):
    for pat, cat in NAME_CAT:
        if re.match(pat, name):
            return cat
    return ""


def main():
    lines = []

    def log(s=""):
        print(s)
        lines.append(s)

    c = pd.read_csv(BASE / f"data/derived/{TAG}candidates.csv", keep_default_na=False)
    forms = sorted(set(c.formula))
    clf = LipidClassifier(PARENT / "classifier/lipid_classifier.joblib", alpha=0.05)
    res = {}
    for i in range(0, len(forms), 2000):
        chunk = forms[i:i + 2000]
        for f, r in zip(chunk, clf.predict_many(chunk)):
            pl = r["LIPID"]["probability"] if r["LIPID"]["label"] == "lipid" else 1 - r["LIPID"]["probability"]
            res[f] = {"p_lipid": round(pl, 3),
                      "lipid_label": r["LIPID"]["label"], "lipid_set": "|".join(k for k, _ in r["LIPID"]["set_95"]),
                      "category": r["CATEGORY"]["label"], "p_category": r["CATEGORY"]["probability"],
                      "category_set": "|".join(k for k, _ in r["CATEGORY"]["set_95"]),
                      "main_class": r["MAIN_CLASS"]["label"], "p_class": r["MAIN_CLASS"]["probability"],
                      "distance": r["distance_to_lipids"], "lipid_like": r["lipid_like"]}
    cl = pd.concat([c, pd.DataFrame([res[f] for f in c.formula])], axis=1)
    cl.to_csv(BASE / f"data/derived/{TAG}candidates_classified.csv", index=False)
    log(f"04 — CLASSIFIER ON CANDIDATE FORMULAS · {len(forms):,} distinct formulas, {len(cl):,} candidate rows")

    pk = pd.read_csv(PEAKS, keep_default_na=False)
    pk = pk.drop(columns="peak", errors="ignore")      # peaks are numbered by row, as in 03
    pk.insert(0, "peak", range(1, len(pk) + 1))
    rows = []
    for _, p in pk.iterrows():
        r = {"peak": p.peak, "table": p.table, "kind": p.kind, "compound": p.compound, "ion": p.ion,
             "formula_printed": p[FCOL], "consistent": p.get("consistent", ""),
             "name_category": p["name_category"] if "name_category" in p and p["name_category"] else name_category(p.compound)}
        pr = cl[(cl.peak == p.peak) & (cl.is_printed == "yes")].head(1)
        if len(pr):
            x = pr.iloc[0]
            r.update({"printed_p_lipid": x.p_lipid, "printed_category": x.category,
                      "printed_category_set": x.category_set, "printed_lipid_like": x.lipid_like,
                      "category_agrees": "yes" if x.category == r["name_category"] else
                      ("in set" if r["name_category"] and r["name_category"] in x.category_set.split("|") else "no")})
        for w in ("reported", "typical"):
            s = cl[(cl.peak == p.peak) & (cl.window == w)]
            lip = s[(s.lipid_label == "lipid") & s.lipid_like]
            r[f"{w}_n_candidates"] = len(s)
            r[f"{w}_n_lipid_and_lipidlike"] = len(lip)
            r[f"{w}_categories_of_lipid_candidates"] = ";".join(f"{k}:{v}" for k, v in lip.category.value_counts().items())
            alt = s[s.lipidmaps_classes.str.contains(r"\[GL0[57]\]", regex=True)]
            r[f"{w}_GL05_GL07_alternatives"] = "; ".join(
                f"{a.formula} {a.ion} p_lipid={a.p_lipid:.2f} LL={'yes' if a.lipid_like else 'no'} {a.category}/{a.main_class[:30]}"
                for a in alt.itertuples())
        rows.append(r)
    pc = pd.DataFrame(rows)
    pc.to_csv(BASE / f"data/derived/{TAG}peaks_classified.csv", index=False)

    L = pc[pc.kind == "lipid"]
    have = L[L.printed_p_lipid.notna()]
    log(f"\nThesis lipid peaks: {len(L)}; printed formula valid and found: {len(have)}")
    log(f"  printed formula called lipid by the classifier: {(have.printed_p_lipid >= 0.5).sum()} of {len(have)}; "
        f"lipid-like by the distance check: {have.printed_lipid_like.astype(bool).sum()}")
    log(f"  predicted category = category of the named compound: {(have.category_agrees == 'yes').sum()}; "
        f"only within the 95 % set: {(have.category_agrees == 'in set').sum()}; disagrees: {(have.category_agrees == 'no').sum()}")
    for _, x in have[have.category_agrees != "yes"].iterrows():
        log(f"    #{x.peak} {x.compound} ({x.name_category}) -> {x.printed_category} [set {x.printed_category_set}], p_lipid {x.printed_p_lipid:.2f}")
    for w in ("reported", "typical"):
        log(f"\n  window {w}: lipid peaks, candidates called lipid and lipid-like (median) "
            f"{L[f'{w}_n_lipid_and_lipidlike'].median():.0f} of {L[f'{w}_n_candidates'].median():.0f}; "
            f"peaks with candidates in more than one category: "
            f"{(L[f'{w}_categories_of_lipid_candidates'].str.count(':') > 1).sum()} of {len(L)}")
    log("\n  galactolipid / betaine alternatives (typical window), classifier view:")
    for _, x in pc[pc["typical_GL05_GL07_alternatives"] != ""].iterrows():
        log(f"    #{x.peak} {x.compound} {x.ion}: {x['typical_GL05_GL07_alternatives']}")
    (BASE / f"results/{TAG}04_classify.log").write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
