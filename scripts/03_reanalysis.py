#!/usr/bin/env python
"""
03_reanalysis.py — Microalgae MALDI assignments with search windows fixed by instrument type and a
category model that never saw the published formulas (protocol: see README.md).

Reads the peak tables of data/derived, trains the held-out category model and reads the released
classifier (detection and distance check for the candidates; category for comparison).

Usage (repository root):  python scripts/03_reanalysis.py [--parent=PATH] [--jobs=16]
  --parent  clone of lipid-formula-classifier (default ../lipid-formula-classification)
Output: results/03_{rows,recovery,candidates,alternative_counts,alternatives,category}.csv
        and results/03_reanalysis.log
"""
import re
import sys
from multiprocessing import Pool
from pathlib import Path

BASE = Path(__file__).resolve().parent.parent
OPT = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--") and "=" in a)
PARENT = Path(OPT.get("parent", BASE.parent / "lipid-formula-classification")).resolve()
sys.path.insert(0, str(PARENT / "scripts"))

import numpy as np                      # noqa: E402
import pandas as pd                     # noqa: E402
import merged_common as mc              # noqa: E402

mc.RES = BASE / "results"               # write here, not into the classifier repository
CHL = BASE / "data/derived"
JOBS = int(OPT.get("jobs", 16))
m15 = mc._load("m15", "15_phase6_adversarial.py")
sys.path.insert(0, str(mc.BASE / "classifier"))

E = 0.00054857990946
H, NA, K = 1.00782503207, 22.9897692809, 38.96370668
POS = {"[M+H]+": H, "[M+Na]+": NA, "[M+K]+": K}
ELECTRON_TRANSFER = {"M+•": 0.0, **POS}
NEG = {"[M-H]-": -H, "M-•": 0.0}
# windows (ppm): primary first
TOF, FT = (20, 10, 50), (2, 1, 5)
# name, peak file, ions, polarity sign, windows, m/z column, printed decimals, algal
STUDIES = [
    ("Calderon 2024", "peaks_checked.csv", ELECTRON_TRANSFER, 1, TOF, "mz_calculated", 3, True),
    ("Bianco 2024", "bianco2024_peaks.csv", NEG, -1, TOF, "mz_observed", 2, True),
    ("Krismer 2015", "krismer2015_peaks.csv", POS, 1, FT, "mz_measured", 5, True),
    ("Shanta 2020", "shanta2020_peaks.csv", POS, 1, TOF, "mz_measured", 2, True),
    ("Li 2022", "li2022_peaks.csv", POS, 1, TOF, "mz_measured", 2, True),
    ("cocoa control", "giraldo2020_peaks.csv", POS, 1, TOF, "mz_measured", 3, False),
]
LEVELS = ("primary", "strict", "lenient")
NAME_CAT = [(r"^(TG|DG|MG|MGDG|DGDG|SQDG|DGTS)\b", "Glycerolipids"),
            (r"^(PA|PC|PE|PG|PS|PI|LPE|LPC)\b", "Glycerophospholipids"),
            (r"^Cer\b", "Sphingolipids")]
GL_PUBLISHED = re.compile(r"^\[?\s*(MGDG|DGDG|SQDG|MGMG|DGMG|SQMG|DGTS|DGTA|DGCC|MGTS|LDGTS)\b")


def group_of(compound):
    head = re.split(r"[ (]", compound.lstrip("["))[0]
    return {"MGDG": "MGDG", "DGDG": "DGDG", "SQDG": "SQDG", "DGTS": "betaine", "DGTA": "betaine"}.get(head, "other")


def canon(f):
    e, why = mc.parsear(f)
    return None if why else mc.hill(e)


def passes_rules(f):
    """Kind & Fiehn 2007 rules 1, 2, 4, 5, 6 (CHNOPS), as written in the protocol."""
    e, why = mc.parsear(f)
    if why:
        return False
    c, h, n, o, p, s = (e.get(k, 0) for k in "CHNOPS")
    if set(k for k in e if k != "_carga") - set("CHNOPS") or not m15.valida(e):
        return False
    m = m15.masa_de({k: v for k, v in e.items() if k != "_carga"})
    lim = ((39, 72, 20, 20, 9, 10) if m < 500 else (78, 126, 25, 27, 9, 14) if m < 1000
           else (156, 236, 32, 63, 9, 14) if m < 2000 else None)
    if lim is None or any(v > x for v, x in zip((c, h, n, o, p, s), lim)):
        return False
    if not (0.2 <= h / c <= 3.1 and n / c <= 1.3 and o / c <= 1.2 and p / c <= 0.3 and s / c <= 0.8):
        return False
    if min(n, o, p, s) > 1 and not (n < 10 and o < 20 and p < 4 and s < 3):
        return False
    if min(n, o, p) > 3 and not (n < 11 and o < 22 and p < 6):
        return False
    if min(o, p, s) > 1 and not (o < 14 and p < 3 and s < 3):
        return False
    if min(p, s, n) > 1 and not (p < 3 and s < 3 and n < 4):
        return False
    if min(n, o, s) > 6 and not (n < 19 and o < 14 and s < 8):
        return False
    return True


def read_rows():
    rows = []
    for name, file, ions, sign, windows, col, dec, algal in STUDIES:
        t = pd.read_csv(CHL / file, dtype=str, keep_default_na=False)
        for i, p in enumerate(t.to_dict("records")):
            if p["kind"] != "lipid":
                continue
            printed = p.get("formula_printed") or p.get("formula")
            used = p.get("formula") or printed
            cat = p.get("name_category") or next((c for pat, c in NAME_CAT if re.match(pat, p["compound"])), "")
            rows.append({"study": name, "algal": algal, "row": i + 1, "compound": p["compound"], "ion": p["ion"],
                         "group": group_of(p["compound"]), "published_category": cat,
                         "formula": canon(used), "formula_as_printed": canon(printed),
                         "mz": float(p[col]), "abs_ppm": float(p["abs_ppm"]) if p.get("abs_ppm") else np.nan,
                         "consistent": p.get("consistent", "") != "NO", "searchable": p["ion"] in ions,
                         "decimals": dec})
    r = pd.DataFrame(rows)
    assert r.formula.notna().all() and (r.published_category != "").all()
    return r


def search(args):
    """Candidates of one row at the widest window: (row index, reading, formula, ion, |ppm|)."""
    idx, mzs, ions, sign, wmax, allow_da, lib, lib_mass = args
    out = []
    for reading, mz in enumerate(mzs):
        for ion, add in ions.items():
            M = mz + sign * E - add
            tol_da = wmax * 1e-6 * mz + allow_da
            ppm_n = tol_da / M * 1e6
            lo, hi = np.searchsorted(lib_mass, [M - tol_da, M + tol_da])
            found = set(lib[lo:hi]) | set(m15.enumerar_cerca(M, ppm_n, set()))
            for f in found:
                if passes_rules(f):
                    theo = m15.masa_de({k: v for k, v in mc.parsear(f)[0].items() if k != "_carga"}) + add - sign * E
                    d = abs(mz - theo)
                    if d <= tol_da + 1e-9:
                        out.append((idx, reading, f, ion, max(0.0, d - allow_da) / mz * 1e6))
    return out


def forest(X, y, seed):
    from sklearn.ensemble import RandomForestClassifier
    m = RandomForestClassifier(n_estimators=500, n_jobs=JOBS, random_state=seed, class_weight="balanced")
    return m.fit(X, y)


def quart(x):
    q = np.percentile(x, [25, 50, 75]) if len(x) else [np.nan] * 3
    return {"q25": q[0], "median": q[1], "q75": q[2]}


def main():
    log = mc.logger("03_reanalysis")
    log("03 — ALGAL MALDI REANALYSIS (protocol: README.md)")
    r = read_rows()
    d, _ = mc.load_entries()
    classes = d.groupby("hill").MAIN_CLASS.agg(lambda s: ";".join(sorted(set(s)))).to_dict()
    listed = set(d.hill)

    # ---------------------------------------------------------------- held-out category model
    held = set(r.formula) | set(r.formula_as_printed.dropna())
    train = d[~d.hill.isin(held)]
    log(f"\nheld out: {len(held)} published formulas ({len(held & listed)} listed in LIPID MAPS), "
        f"{len(d) - len(train):,} of {len(d):,} entries removed; {len(train):,} left")
    assert not set(train.hill) & held
    X = mc.features(train.hill.tolist(), sets=["R2C"])["R2C"]
    Xp = mc.features(r.formula.tolist(), sets=["R2C"])["R2C"]
    labels, y = np.unique(train.CATEGORY.to_numpy(), return_inverse=True)
    preds = {}
    for seed in range(5):
        m = forest(X, y, seed)
        P = m.predict_proba(Xp)
        preds[seed] = np.array([str(labels[i]).split(" [")[0] for i in m.classes_[P.argmax(1)]])
        if seed == 0:
            r["heldout_category"], r["heldout_p"] = preds[0], P.max(1).round(3)
        del m
    r["heldout_seeds_agreeing"] = sum((preds[s] == r.published_category.to_numpy()).astype(int) for s in range(5))

    import joblib
    from features import FEATURES, featurize
    pkg = joblib.load(mc.BASE / "classifier/lipid_classifier.joblib")
    L = pkg["levels"]["CATEGORY"]
    r["released_category"] = [str(L["classes"][i]).split(" [")[0]
                              for i in L["model"].classes_[L["model"].predict_proba(Xp).argmax(1)]]

    # ---------------------------------------------------------------- recovery
    theo_add = {name: ions for name, _, ions, *_ in STUDIES}
    signs = {s[0]: s[3] for s in STUDIES}
    windows = {s[0]: dict(zip(LEVELS, s[4])) for s in STUDIES}
    err, allow = [], []
    for x in r.itertuples():
        a = 0.5 * 10 ** -x.decimals / x.mz * 1e6
        allow.append(a)
        if not x.searchable:
            err.append(np.nan)
            continue
        theo = (m15.masa_de({k: v for k, v in mc.parsear(x.formula)[0].items() if k != "_carga"})
                + theo_add[x.study][x.ion] - signs[x.study] * E)
        # Calderon: the table gives |delta| of an unprinted measured value
        err.append(x.abs_ppm if x.study == "Calderon 2024" and x.consistent else abs(x.mz - theo) / theo * 1e6)
    r["error_ppm"], r["allowance_ppm"] = np.round(err, 3), np.round(allow, 3)
    r["passes_rules"] = r.formula.map(passes_rules)
    for lv in LEVELS:
        r[f"recovered_{lv}"] = [bool(x.searchable and x.error_ppm <= windows[x.study][lv] + x.allowance_ppm)
                                for x in r.itertuples()]

    # ---------------------------------------------------------------- candidates
    master = pd.read_parquet(mc.DATOS / "master.parquet")
    master = master[master.label.isin(["lipid", "non_lipid"])]
    lib = [f for f in master.formula if set(mc.parsear(f)[0]) - {"_carga"} <= set("CHNOPS")]
    lm = np.array([m15.masa_de({k: v for k, v in mc.parsear(f)[0].items() if k != "_carga"}) for f in lib])
    o = np.argsort(lm)
    lib, lm = np.array(lib)[o], lm[o]
    tasks = []
    for idx, x in enumerate(r.itertuples()):
        mzs = [x.mz]
        if x.study == "Calderon 2024":
            mzs = [x.mz * (1 + s * x.abs_ppm * 1e-6) for s in (1, -1)]
        tasks.append((idx, mzs, theo_add[x.study], signs[x.study], max(windows[x.study].values()),
                      0.5 * 10 ** -x.decimals, lib, lm))
    with Pool(JOBS) as pool:
        hits = [h for part in pool.map(search, tasks, chunksize=1) for h in part]
    c = pd.DataFrame(hits, columns=["idx", "reading", "formula", "ion", "ppm"])
    forms = sorted(set(c.formula))
    log(f"candidates: {len(c):,} rows, {len(forms):,} distinct formulas")

    LD, nov = pkg["levels"]["LIPID"], pkg["novelty"]
    idxn = [FEATURES.index(k) for k in nov["features"]]
    lip = []
    for i in range(0, len(forms), 20000):
        part = forms[i:i + 20000]
        Xc = mc.features(part, sets=["R2C"])["R2C"]
        P = np.zeros((len(part), len(LD["classes"])))
        P[:, LD["model"].classes_] = LD["model"].predict_proba(Xc)
        dist = nov["detector"].score(np.array([np.array(featurize(f))[idxn] for f in part]))
        lip += list((np.array([str(k) for k in LD["classes"]])[P.argmax(1)] == "lipid")
                    & (dist <= nov["thresholds"]["0.95"]))
    lipid = dict(zip(forms, lip))
    c["listed"] = c.formula.isin(listed)
    c["accepted"] = c.formula.map(lipid)
    c["gl"] = c.formula.map(lambda f: bool(re.search(r"\[GL0[57]\]", classes.get(f, ""))))
    pub = c.idx.map(dict(enumerate(zip(r.formula, r.ion))))
    c["is_published"] = [(f, i) == p for f, i, p in zip(c.formula, c.ion, pub)]

    for lv in LEVELS:
        w = c.idx.map(lambda i: windows[r.study[i]][lv])
        s = c[c.ppm <= w + 1e-9]
        for col, g in (("all", s), ("listed", s[s.listed]), ("accepted", s[s.accepted])):
            n = g.groupby(["idx", "reading"]).size()
            readings = {t[0]: len(t[1]) for t in tasks}
            r[f"n_{col}_{lv}"] = [sum(n.get((i, k), 0) for k in range(readings[i])) / readings[i]
                                  for i in range(len(r))]
        alt = s[s.gl & ~s.is_published]
        for col, g in (("alt", alt), ("alt_accepted", alt[alt.accepted])):
            have = set(zip(g.idx, g.reading))
            r[f"{col}_{lv}"] = [np.mean([(i, k) in have for k in range(len(tasks[i][1]))]) for i in range(len(r))]
        if lv == "primary":
            a = alt.drop_duplicates(["idx", "formula", "ion"])
            a = a.assign(study=a.idx.map(r.study), compound=a.idx.map(r.compound), published_ion=a.idx.map(r.ion),
                         main_class=a.formula.map(classes))
            a = a[~a.compound.str.match(GL_PUBLISHED)]
            a[["study", "idx", "compound", "published_ion", "formula", "ion", "ppm", "accepted", "main_class"]] \
                .round(2).to_csv(mc.RES / "03_alternatives.csv", index=False)
    r.to_csv(mc.RES / "03_rows.csv", index=False)

    # ---------------------------------------------------------------- summaries
    names = [s[0] for s in STUDIES]
    scopes = [(n, r[r.study == n]) for n in names[:5]] + [("five algal studies", r[r.algal]),
                                                           (names[5], r[~r.algal])]
    rec, cand, alts, cat = [], [], [], []
    for name, s in scopes:
        ok = s[s.searchable & s.consistent]
        for lv in LEVELS:
            win = "/".join(str(v) for v in sorted({windows[n][lv] for n in s.study.unique()}))
            rec.append({"study": name, "window": lv, "ppm": win, "rows": len(s),
                        "searchable": int(s.searchable.sum()), "recovered_all": int(s[f"recovered_{lv}"].sum()),
                        "consistent": len(ok), "recovered_consistent": int(ok[f"recovered_{lv}"].sum()),
                        "formulas_consistent": ok.formula.nunique(),
                        "formulas_recovered": ok[ok[f"recovered_{lv}"]].formula.nunique(),
                        "fail_rules": int((~ok.passes_rules).sum())})
            for col in ("all", "listed", "accepted"):
                cand.append({"study": name, "window": lv, "ppm": win, "set": col, "rows": int(s.searchable.sum()),
                             **quart(s[s.searchable][f"n_{col}_{lv}"])})
            e = s[s.searchable & ~s.compound.str.match(GL_PUBLISHED)]
            alts.append({"study": name, "window": lv, "ppm": win, "eligible_rows": len(e),
                         "alt_rows": e[f"alt_{lv}"].sum(), "alt_rows_accepted": e[f"alt_accepted_{lv}"].sum()})
        cons = s[s.consistent]
        for subset, t in (("consistent", cons), ("recovered primary", cons[cons.recovered_primary])):
            for kind, key in (("all", None), ("category", "published_category"), ("group", "group")):
                for val, g in ([("all", t)] if key is None else t.groupby(key)):
                    f = g.drop_duplicates("formula")
                    cat.append({"study": name, "subset": subset, "by": kind, "value": val, "rows": len(g),
                                "heldout_agree": int((g.heldout_category == g.published_category).sum()),
                                "released_agree": int((g.released_category == g.published_category).sum()),
                                "formulas": len(f),
                                "heldout_agree_formulas": int((f.heldout_category == f.published_category).sum()),
                                "released_agree_formulas": int((f.released_category == f.published_category).sum())})
    for tab, rows in (("recovery", rec), ("candidates", cand), ("alternative_counts", alts), ("category", cat)):
        t = pd.DataFrame(rows)
        t.to_csv(mc.RES / f"03_{tab}.csv", index=False)
        log(f"\n=== {tab}\n{t.to_string(index=False)}")

    log("\n=== held-out seeds 0-4: rows agreeing with the published category (consistent rows, algal)")
    a = r[r.algal & r.consistent]
    log(str({s: int((preds[s][a.index] == a.published_category).sum()) for s in range(5)}) + f" of {len(a)}")
    log("\n=== held-out disagreements (consistent rows)")
    bad = r[r.consistent & (r.heldout_category != r.published_category)]
    log(bad[["study", "compound", "formula", "published_category", "heldout_category", "heldout_p",
             "released_category"]].to_string(index=False))
    log("\n=== published formulas failing the element rules")
    log(r[~r.passes_rules][["study", "compound", "formula"]].to_string(index=False) or "none")
    log("\n=== rows not searchable / not consistent")
    log(r[~r.searchable | ~r.consistent][["study", "compound", "ion", "searchable", "consistent"]].to_string(index=False))


if __name__ == "__main__":
    main()
