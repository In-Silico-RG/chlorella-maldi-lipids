#!/usr/bin/env python3
"""
05_synthesis.py — Tables and figures of the manuscript from the outputs of steps 1-4.

Reads, for each dataset, data/derived/<tag>peaks_classified.csv (step 4) and
data/derived/<tag>candidates_per_peak.csv (step 3, window widths) and the step-1 peak files (printed |Δppm|), and writes:
  results/05_datasets.csv/.tex       Table 1: the datasets
  results/05_results.csv/.tex        Table 2: printed formulas found, called lipid, category agrees,
                                     candidates called lipid and lipid-like per peak (median)
  results/05_disagreements.csv       Table S1: printed formulas whose predicted category differs
  results/05_gl_alternatives.csv     peaks with a galactolipid/SQDG (GL05) or betaine (GL07)
                                     candidate called lipid and lipid-like, other than the published assignment
  figures/05_ambiguity.pdf/.png      Fig. 1: candidates per peak against the window width
  results/05_synthesis.log
Only lipid peaks (kind == "lipid") are counted.

Usage:  python3 scripts/05_synthesis.py [--drop=thesis]   (needs pandas and matplotlib only)
"""
import re
import sys
from pathlib import Path

import pandas as pd

BASE = Path(__file__).resolve().parent.parent
OPT = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--") and "=" in a)
DROP = set(filter(None, OPT.get("drop", "").split(",")))
D = BASE / "data/derived"

PEAKS = {"": "peaks_checked.csv"}             # step-1 peak files (row order = peak number)
# name, file tag, organism, instrument and matrix, polarity, typical window (ppm), source
SETS = [
    ("Calderón 2024", "", "Chlorella vulgaris", "MALDI-TOF, DCTB", "+", 20,
     "Anal. Methods 16:5652; tables of Claro Trillos 2023 (UIS thesis), Tables 3-5"),
    ("Bianco 2024", "bianco2024_", "Chlorella vulgaris", "MALDI-TOF, DAN/9AA", "−", 50,
     "Int. J. Mol. Sci. 25:5919, Table S2"),
    ("Krismer 2015", "krismer2015_", "Chlamydomonas reinhardtii (single cells)", "MALDI-FT-ICR, DHB", "+", 5,
     "Appl. Environ. Microbiol., Table S2"),
    ("Shanta 2020", "shanta2020_", "Chlamydomonas reinhardtii (few cells)", "MALDI-TOF", "+", 50,
     "Anal. Chem. 92:6213, Table S1"),
    ("Li 2022", "li2022_", "Selenastrum capricornutum (single cells)", "MALDI-TOF", "+", 50,
     "Chem. Res. Toxicol. 35:606, Table S1"),
    ("cocoa control", "giraldo2020_", "Theobroma cacao, sunflower oil", "MALDI-TOF, DHB", "+", 20,
     "Giraldo Dávila 2020 (UIS MSc thesis), Tables 1-2"),
]
SETS = [s for s in SETS if s[0].split()[0].lower() not in DROP]
GL_NAMES = re.compile(r"^\[?\s*(MGDG|DGDG|SQDG|DGTS|DGTA|DGCC|MGTS|MGMG|DGMG|SQMG)\b")


def alternatives(cell):
    """Parse the GL05/GL07 alternatives written by step 4: 'FORMULA ION p_lipid=x Category/Class'."""
    out = []
    for a in str(cell).split("; ") if isinstance(cell, str) and cell else []:
        m = re.match(r"(\S+) (\S+) p_lipid=([\d.]+) LL=(yes|no) ([^/]+)/(.*)", a)
        if m:
            out.append({"formula": m[1], "ion": m[2], "p_lipid": float(m[3]), "lipid_like": m[4] == "yes",
                        "category": m[5], "main_class": m[6]})
    return out


def tex_table(df, path, caption):
    cols = "l" + "r" * (df.shape[1] - 1)
    body = "\n".join(" & ".join(str(v) for v in r) + r" \\" for r in df.itertuples(index=False))
    path.write_text(f"% {caption}\n\\begin{{tabular}}{{{cols}}}\n\\hline\n"
                    + " & ".join(df.columns) + r" \\" + "\n\\hline\n" + body + "\n\\hline\n\\end{tabular}\n")


def main():
    log_lines = []

    def log(s=""):
        print(s)
        log_lines.append(s)

    log("05 — SYNTHESIS OF STEPS 1-4" + (f" (dropped: {', '.join(sorted(DROP))})" if DROP else ""))
    t1, t2, dis, gla, pts, skipped, eligible = [], [], [], [], [], [], {}
    for name, tag, org, inst, pol, typ, src in SETS:
        pc = pd.read_csv(D / f"{tag}peaks_classified.csv")
        cpp = pd.read_csv(D / f"{tag}candidates_per_peak.csv")
        width = cpp[cpp.window == "reported"].set_index("peak").ppm
        L = pc[pc.kind == "lipid"].copy()
        L["window_ppm"] = L.peak.map(width)
        raw = pd.read_csv(D / PEAKS.get(tag, f"{tag}peaks.csv"))
        L["abs_ppm"] = L.peak.map(dict(zip(range(1, len(raw) + 1), pd.to_numeric(raw.abs_ppm, errors="coerce"))))
        have = L[L.printed_p_lipid.notna()]
        t1.append({"Dataset": name, "Organism": org, "Instrument": inst, "Ions": pol,
                   "Lipid peaks": len(L), "Reported |Δ| (ppm, median)": f"{L.abs_ppm.median():.1f}",
                   "Typical window (ppm)": typ, "Source": src})
        agree = (have.category_agrees == "yes").sum()
        t2.append({"Dataset": name, "Lipid peaks": len(L), "Printed formula found": len(have),
                   "Called lipid": int((have.printed_p_lipid >= 0.5).sum()),
                   "Lipid-like (distance)": int(have.printed_lipid_like.astype(bool).sum()),
                   "Category agrees": int(agree),
                   "Candidates, reported window": f"{L.reported_n_lipid_and_lipidlike.median():g}",
                   "Candidates, typical window": f"{L.typical_n_lipid_and_lipidlike.median():g}"})
        for _, x in have[have.category_agrees != "yes"].iterrows():
            dis.append({"dataset": name, "peak": x.peak, "compound": x.compound, "ion": x.ion,
                        "formula": x.formula_printed, "published_category": x.name_category,
                        "predicted_category": x.printed_category, "p_lipid": x.printed_p_lipid,
                        "set_95": x.printed_category_set, "agrees": x.category_agrees})
        for _, x in L.iterrows():
            if not GL_NAMES.match(str(x.compound)):     # published as another class: eligible for alternatives
                eligible[name] = eligible.get(name, 0) + 1
                alts = [a for a in alternatives(x.reported_GL05_GL07_alternatives)
                        if a["p_lipid"] >= 0.5 and a["lipid_like"]
                        and not (a["formula"] == x.formula_printed and a["ion"] == x.ion)]
                if alts:
                    gla.append({"dataset": name, "peak": x.peak, "compound": x.compound, "ion": x.ion,
                                "n_alternatives": len(alts),
                                "alternatives": "; ".join(f"{a['formula']} {a['ion']} ({a['main_class'].split(' [')[0]}, "
                                                          f"p_lipid {a['p_lipid']:.2f})" for a in alts)})
            # where the |Δppm| is computed against the generated formula (Shanta, Li), a formula that
            # does not match the printed theoretical m/z gives a meaningless window: left out of Fig. 1
            if "ppm_measured_vs_formula" in raw and x.consistent == "NO":
                skipped.append(f"{name} #{x.peak} {x.compound} {x.ion} (window {x.window_ppm:.0f} ppm)")
                continue
            pts.append({"dataset": name, "peak": x.peak, "window_ppm": x.window_ppm,
                        "n_reported": x.reported_n_lipid_and_lipidlike})

    t1, t2 = pd.DataFrame(t1), pd.DataFrame(t2)
    R = BASE / "results"
    t1.to_csv(R / "05_datasets.csv", index=False)
    t2.to_csv(R / "05_results.csv", index=False)
    pd.DataFrame(dis).to_csv(R / "05_disagreements.csv", index=False)
    gl = pd.DataFrame(gla, columns=["dataset", "peak", "compound", "ion", "n_alternatives", "alternatives"])
    gl.to_csv(R / "05_gl_alternatives.csv", index=False)
    tex_table(t1.drop(columns="Source"), R / "05_datasets.tex", "Table 1, from 05_synthesis.py")
    tex_table(t2, R / "05_results.tex", "Table 2, from 05_synthesis.py")

    log("\nTable 1 — datasets")
    log(t1.drop(columns="Source").to_string(index=False))
    log("\nTable 2 — results (lipid peaks; candidates = called lipid and lipid-like, median per peak)")
    log(t2.to_string(index=False))
    log(f"\nTable S1 — printed formulas whose predicted category differs: {len(dis)}")
    for d in dis:
        log(f"  {d['dataset']:12s} #{d['peak']:<3} {d['compound']:22s} {d['formula']:12s} "
            f"{d['published_category']} → {d['predicted_category']} ({d['agrees']}; set {d['set_95']})")
    log(f"\nPeaks published as another class with a GL05/GL07 candidate called lipid and lipid-like (reported "
        f"window): {len(gl)} of {sum(eligible.values())} eligible peaks (not published as GL05/GL07)")
    for n, *_ in SETS:
        log(f"  {n}: {(gl.dataset == n).sum()} of {eligible.get(n, 0)} eligible "
            f"({(t2.set_index('Dataset').loc[n, 'Lipid peaks'])} lipid peaks)")

    # Fig. 1: ambiguity against window width
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    P = pd.DataFrame(pts).dropna(subset=["window_ppm"])
    pal = ["#2b6cb0", "#c05621", "#2f855a", "#805ad5", "#b7791f", "#4a5568"]
    fig, ax = plt.subplots(figsize=(3.5, 2.8), layout="constrained")
    for k, (name, *_rest) in enumerate(SETS):
        s = P[P.dataset == name]
        ax.scatter(s.window_ppm, s.n_reported + 1, s=12, alpha=0.75, color=pal[k % len(pal)],
                   edgecolor="none", label=name)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("window around the peak (ppm)")
    ax.set_ylabel("candidates called lipid + 1")
    ax.grid(color="#e5e5e5", lw=0.6)
    ax.legend(fontsize=6.5, frameon=False, loc="upper left")
    F = BASE / "figures"
    F.mkdir(exist_ok=True)
    for ext in ("pdf", "png"):
        fig.savefig(F / f"05_ambiguity.{ext}", dpi=300)
    rho = P[["window_ppm", "n_reported"]].corr(method="spearman").iloc[0, 1]
    log(f"\nFig. 1 — left out (formula inconsistent with the printed theoretical m/z): {'; '.join(skipped)}")
    off = P[P.window_ppm > 100.5]
    log(f"Fig. 1 — windows above 100 ppm: {len(off)} ({off.groupby('dataset').size().to_dict()}); printed m/z "
        f"far from the formula (systematic in Shanta 2020: measured below theory)")
    log(f"Fig. 1 — {len(P)} lipid peaks with a window; Spearman ρ(window, candidates) = {rho:.2f}")
    (R / "05_synthesis.log").write_text("\n".join(log_lines) + "\n")


if __name__ == "__main__":
    main()
