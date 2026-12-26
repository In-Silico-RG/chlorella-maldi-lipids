#!/usr/bin/env python
"""
04_sensitivity.py — Post hoc sensitivity analyses (written after the results of step 3 were known):
plausible ions for the alternative assignments, recovery without rounding allowance, Li 2022
decimals row by row, and the split by published fragmentation support (data/source_evidence.csv).

Usage (repository root):  python scripts/04_sensitivity.py [--parent=PATH] [--jobs=16]
Output: results/04_{rows,recovery,msms_split,candidates,alternative_counts,alternatives}.csv
"""
import importlib.util
import re
import sys
from multiprocessing import Pool
from pathlib import Path

spec = importlib.util.spec_from_file_location("m106", Path(__file__).with_name("03_reanalysis.py"))
m106 = importlib.util.module_from_spec(spec)
sys.modules["m106"] = m106  # the worker pool pickles m106.search by module name
spec.loader.exec_module(m106)

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

mc, m15, CHL, JOBS = m106.mc, m106.m15, m106.CHL, m106.JOBS
LEVELS = m106.LEVELS
FILES = {s[0]: (s[1], s[5]) for s in m106.STUDIES}
NAMES = [s[0] for s in m106.STUDIES]
IONS = {s[0]: s[2] for s in m106.STUDIES}
SIGN = {s[0]: s[3] for s in m106.STUDIES}
WIN = {s[0]: dict(zip(LEVELS, s[4])) for s in m106.STUDIES}
NEGATIVE, DCTB = "Bianco 2024", "Calderon 2024"
ALKALI, PROT_ALKALI = {"[M+Na]+", "[M+K]+"}, {"[M+H]+", "[M+Na]+", "[M+K]+"}
# m/z of the Bianco Table S2 precursors whose species have MS/MS spectra of the Wakame extract
OTHER_SAMPLE = {"819.56", "835.56", "765.48", "719.50", "688.49"}
KRISMER_MSMS = {("MGDG 34:7", "[M+Na]+"), ("DGTS 34:3", "[M+H]+")}


def plausible(study, kind, ion, neg_galacto=False):
    if study == NEGATIVE:
        return ion == "[M-H]-" and (kind == "sulfo" or (neg_galacto and kind == "galacto"))
    return ion in (PROT_ALKALI if kind == "betaine" else ALKALI)


def rows_and_strings():
    r = m106.read_rows()
    mzs, sup = [], []
    cache = {n: pd.read_csv(CHL / FILES[n][0], dtype=str, keep_default_na=False) for n in NAMES}
    for x in r.itertuples():
        p = cache[x.study].iloc[x.row - 1]
        s = p[FILES[x.study][1]]
        mzs.append(s)
        if x.study == "Shanta 2020":
            sup.append("this row" if p["cid_confirmed"] else "no")
        elif x.study == "Li 2022":
            sup.append("this row" if p["msms_confirmed"] else "no")
        elif x.study == "Krismer 2015":
            name = x.compound.replace("DGDG(", "DGDG (").replace("(", "").replace(")", "")
            sup.append("this row" if (name, x.ion) in KRISMER_MSMS else "no")
        elif x.study == NEGATIVE:
            sup.append("other sample" if s in OTHER_SAMPLE else "no")
        else:
            sup.append("no")
    r["mz_string"], r["msms"] = mzs, sup
    r["decimals_row"] = [len(s.split(".")[1]) if "." in s else 0 for s in mzs]
    r["decimals_used"] = np.where(r.study == "Li 2022", r.decimals_row, r.decimals)
    return r


def main():
    log = mc.logger("04_sensitivity")
    log("04 — ALGAL MALDI, POST HOC SENSITIVITY")
    r = rows_and_strings()
    old = pd.read_csv(mc.RES / "03_rows.csv")
    assert (old.study.to_numpy() == r.study.to_numpy()).all() and (old.row.to_numpy() == r.row.to_numpy()).all()
    r["heldout_category"], r["released_category"] = old.heldout_category, old.released_category
    d, _ = mc.load_entries()
    classes = d.groupby("hill").MAIN_CLASS.agg(lambda s: ";".join(sorted(set(s)))).to_dict()
    listed = set(d.hill)

    # ------------------------------------------------------------- errors and recovery
    err = []
    for x in r.itertuples():
        if not x.searchable:
            err.append(np.nan)
            continue
        theo = (m15.masa_de({k: v for k, v in mc.parsear(x.formula)[0].items() if k != "_carga"})
                + IONS[x.study][x.ion] - SIGN[x.study] * m106.E)
        err.append(x.abs_ppm if x.study == DCTB and x.consistent else abs(x.mz - theo) / theo * 1e6)
    r["error_ppm"] = err
    r["passes_rules"] = r.formula.map(m106.passes_rules)
    allow = {"per row (Li 2022)": r.decimals_used, "step-3 setting": r.decimals,
             "per row (Li and Shanta)": np.where(r.study.isin(["Li 2022", "Shanta 2020"]), r.decimals_row, r.decimals),
             "none (strict window)": None}
    for key, dec in allow.items():
        a = 0 if dec is None else 0.5 * 10.0 ** -np.asarray(dec, dtype=float) / r.mz * 1e6
        for lv in LEVELS:
            w = r.study.map(lambda s: WIN[s][lv])
            r[f"rec|{key}|{lv}"] = r.searchable & (r.error_ppm <= w + a + 1e-9)

    # ------------------------------------------------------------- candidates
    master = pd.read_parquet(mc.DATOS / "master.parquet")
    master = master[master.label.isin(["lipid", "non_lipid"])]
    lib = [f for f in master.formula if set(mc.parsear(f)[0]) - {"_carga"} <= set("CHNOPS")]
    lm = np.array([m15.masa_de({k: v for k, v in mc.parsear(f)[0].items() if k != "_carga"}) for f in lib])
    o = np.argsort(lm)
    lib, lm = np.array(lib)[o], lm[o]
    tasks = []
    for idx, x in enumerate(r.itertuples()):
        mzs = [x.mz] if x.study != DCTB else [x.mz * (1 + s * x.abs_ppm * 1e-6) for s in (1, -1)]
        tasks.append((idx, mzs, IONS[x.study], SIGN[x.study], max(WIN[x.study].values()),
                      0.5 * 10.0 ** -x.decimals_used, lib, lm))
    with Pool(JOBS) as pool:
        hits = [h for part in pool.map(m106.search, tasks, chunksize=1) for h in part]
    c = pd.DataFrame(hits, columns=["idx", "reading", "formula", "ion", "ppm"])
    forms = sorted(set(c.formula))
    log(f"candidates: {len(c):,} rows, {len(forms):,} distinct formulas")

    import joblib
    sys.path.insert(0, str(mc.BASE / "classifier"))
    from features import FEATURES, featurize
    pkg = joblib.load(mc.BASE / "classifier/lipid_classifier.joblib")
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
    c["listed"] = c.formula.isin(listed)
    c["accepted"] = c.formula.map(dict(zip(forms, lip)))
    for lv in LEVELS:
        s = c[c.ppm <= c.idx.map(lambda i: WIN[r.study[i]][lv]) + 1e-9]
        for col, g in (("all", s), ("listed", s[s.listed]), ("accepted", s[s.accepted])):
            n = g.groupby(["idx", "reading"]).size()
            r[f"n_{col}_{lv}"] = [sum(n.get((i, k), 0) for k in range(len(t[1]))) / len(t[1])
                                  for i, t in enumerate(tasks)]

    # ------------------------------------------------------------- alternative assignments
    def kind_of(f):
        cl = classes.get(f, "")
        if "[GL07]" in cl:
            return "betaine"
        if "[GL05]" in cl:
            return "sulfo" if "S" in mc.parsear(f)[0] else "galacto"
        return ""

    g = c[c.formula.map(kind_of) != ""].copy()
    g["kind"] = g.formula.map(kind_of)
    g["study"], g["mz_string"] = g.idx.map(r.study), g.idx.map(r.mz_string)
    pub = dict(enumerate(zip(r.formula, r.ion)))
    g = g[[(f, i) != pub[k] for k, f, i in zip(g.idx, g.formula, g.ion)]]
    same_peak = set(zip(r.study, r.mz_string, r.formula, r.ion))
    anywhere = set(zip(r.study, r.formula, r.ion))
    g["src_peak"] = [k in same_peak for k in zip(g.study, g.mz_string, g.formula, g.ion)]
    g["src_any"] = [k in anywhere for k in zip(g.study, g.formula, g.ion)]
    g["ion_ok"] = [plausible(s, k, i) for s, k, i in zip(g.study, g.kind, g.ion)]
    g["ion_ok_neg"] = [plausible(s, k, i, True) for s, k, i in zip(g.study, g.kind, g.ion)]
    variants = {
        "unrestricted": g,
        "source excluded (same peak)": g[~g.src_peak],
        "ion rule": g[g.ion_ok],
        "ion rule + source excluded": g[g.ion_ok & ~g.src_peak],
        "ion rule + source excluded anywhere": g[g.ion_ok & ~g.src_any],
        "ion rule (galactolipid [M-H]- allowed) + source excluded": g[g.ion_ok_neg & ~g.src_peak],
    }
    for v, t in variants.items():
        for lv in LEVELS:
            s = t[t.ppm <= t.idx.map(lambda i: WIN[r.study[i]][lv]) + 1e-9]
            for suffix, u in (("", s), ("_acc", s[s.accepted])):
                have = set(zip(u.idx, u.reading))
                r[f"alt|{v}|{lv}{suffix}"] = [np.mean([(i, k) in have for k in range(len(tasks[i][1]))])
                                              for i in range(len(r))]
    keep = variants["ion rule + source excluded"]
    keep = keep[keep.ppm <= keep.idx.map(lambda i: WIN[r.study[i]]["primary"]) + 1e-9]
    keep = keep[~keep.idx.map(r.compound).str.match(m106.GL_PUBLISHED)].drop_duplicates(["idx", "formula", "ion"])
    keep.assign(compound=keep.idx.map(r.compound), published_ion=keep.idx.map(r.ion))[
        ["study", "idx", "compound", "published_ion", "formula", "ion", "kind", "ppm", "accepted"]] \
        .round(2).to_csv(mc.RES / "04_alternatives.csv", index=False)
    r.to_csv(mc.RES / "04_rows.csv", index=False)

    # ------------------------------------------------------------- summaries
    scopes = [(n, r.study == n) for n in NAMES[:5]] + [("five algal studies", r.algal), (NAMES[5], ~r.algal)]
    rec, cand, alts, split = [], [], [], []
    for name, mask in scopes:
        s = r[mask]
        ok = s[s.searchable & s.consistent]
        eligible = s[s.searchable & ~s.compound.str.match(m106.GL_PUBLISHED)]
        for lv in LEVELS:
            for key in allow:
                rec.append({"study": name, "window": lv, "allowance": key, "consistent": len(ok),
                            "recovered": int(ok[f"rec|{key}|{lv}"].sum())})
            for col in ("all", "listed", "accepted"):
                q = np.percentile(s[s.searchable][f"n_{col}_{lv}"], [25, 50, 75])
                cand.append({"study": name, "window": lv, "set": col, "q25": q[0], "median": q[1], "q75": q[2]})
            for v in variants:
                alts.append({"study": name, "window": lv, "variant": v, "eligible_rows": len(eligible),
                             "alt_rows": eligible[f"alt|{v}|{lv}"].sum(),
                             "alt_rows_accepted": eligible[f"alt|{v}|{lv}_acc"].sum()})
        cons = s[s.consistent]
        for level, t in s.groupby("msms"):
            o_, k_ = t[t.searchable & t.consistent], t[t.consistent]
            e_ = t[t.searchable & ~t.compound.str.match(m106.GL_PUBLISHED)]
            split.append({"study": name, "msms": level, "rows": len(t),
                          "consistent_searchable": len(o_),
                          "recovered": int(o_["rec|per row (Li 2022)|primary"].sum()),
                          "recovered_strict_window": int(o_["rec|none (strict window)|primary"].sum()),
                          "category_rows": len(k_),
                          "heldout_agree": int((k_.heldout_category == k_.published_category).sum()),
                          "released_agree": int((k_.released_category == k_.published_category).sum()),
                          "alt_eligible": len(e_),
                          "alt_unrestricted": e_["alt|unrestricted|primary"].sum(),
                          "alt_restricted": e_["alt|ion rule + source excluded|primary"].sum()})
    for tab, rows in (("recovery", rec), ("candidates", cand), ("alternative_counts", alts), ("msms_split", split)):
        t = pd.DataFrame(rows)
        t.to_csv(mc.RES / f"04_{tab}.csv", index=False)
        log(f"\n=== {tab}\n{t.to_string(index=False)}")


if __name__ == "__main__":
    main()
