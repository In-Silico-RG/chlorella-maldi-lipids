#!/usr/bin/env python3
"""
03_candidates.py — Neutral formulas compatible with each MALDI peak.

For every peak of data/derived/peaks_checked.csv and every usual MALDI ion (M+•, [M+H]+,
[M+Na]+, [M+K]+, [M+NH4]+), the neutral monoisotopic mass is computed from the calculated m/z
printed in the thesis and searched within two windows: the |Δppm| reported for that peak (at
least 1 ppm) plus the precision hidden by the printing (see reported_window) and a typical tolerance
of the instrument (--typical). Candidates come from
  - the library of the parent project: LIPID MAPS formulas and curated non-lipid formulas
    (master.parquet, CHNOPS only), with their LIPID MAPS categories when they are lipids;
  - every valid CHNOPS formula in the window (enumerar_cerca of the parent project).
Masses, validity rules and Hill strings are those of the parent project
(lipid-formula-classification), so the formulas match its classifier.

Usage (needs the parent project):  python3 scripts/03_candidates.py --parent=PATH
Output: data/derived/candidates.csv, data/derived/candidates_per_peak.csv,
        results/03_candidates.log
"""
import csv
import sys
from pathlib import Path

BASE = Path(__file__).resolve().parent.parent
OPT = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--") and "=" in a)
PARENT = Path(OPT.get("parent", BASE.parent / "lipid-formula-classification")).resolve()
sys.path.insert(0, str(PARENT / "scripts"))
import numpy as np                      # noqa: E402
import pandas as pd                     # noqa: E402
import merged_common as mc              # noqa: E402

m15 = mc._load("m15", "15_phase6_adversarial.py")      # enumerar_cerca, masa_de, MASA
E = 0.00054857990946
ADD_POS = {"M+•": 0.0, "[M+H]+": m15.MASA["H"], "[M+Na]+": 22.9897692809, "[M+K]+": 38.96370668,
           "[M+NH4]+": m15.MASA["N"] + 4 * m15.MASA["H"]}
ADD_NEG = {"M-•": 0.0, "[M-H]-": -m15.MASA["H"], "[M+Cl]-": 34.96885268}
POL = OPT.get("polarity", "pos")
ADD = ADD_POS if POL == "pos" else ADD_NEG
SIGN = 1 if POL == "pos" else -1          # positive: m/z = M + add - e; negative: m/z = M + add + e
TOL_TYPICAL = float(OPT.get("typical", 20))
TAG = OPT.get("tag", "")                  # output prefix ('' = the thesis)
PEAKS = BASE / OPT.get("peaks", "data/derived/peaks_checked.csv")
MZCOL = OPT.get("mzcol", "mz_calculated")
FCOL = OPT.get("formcol", "formula_printed")
CHNOPS = {"C", "H", "N", "O", "P", "S"}


def decimals(x):
    x = str(x).strip()
    return len(x.split(".")[1]) if "." in x else 0


def reported_window(mz_str, ppm_str):
    """Reported window (ppm of the ion m/z): the printed |Δppm| (at least 1 ppm) plus what the printing
    hides: half of its last decimal, half of the last decimal of the printed m/z (in ppm), and the
    change of reference (|Δ| is relative to theory, the window to the printed m/z: |Δ|²·1e-6)."""
    mz, d = float(mz_str), float(ppm_str)
    margin = 0.5 * 10 ** -decimals(ppm_str) + 0.5 * 10 ** -decimals(mz_str) / mz * 1e6 + d * d * 1e-6
    return round(max(1.0, d) + margin, 3)


def elements(f):
    e, _ = m15.parsear(f)
    return {k: v for k, v in e.items() if k != "_carga"}


def main():
    log_lines = []

    def log(s=""):
        print(s)
        log_lines.append(s)

    peaks = list(csv.DictReader(PEAKS.open()))
    assert abs(m15.masa_de({"C": 18, "H": 32, "O": 2}) - 280.240230) < 1e-5
    master = pd.read_parquet(mc.DATOS / "master.parquet")
    master = master[master.label.isin(["lipid", "non_lipid"])]
    lib = [f for f in master.formula if set(elements(f)) <= CHNOPS]
    label = dict(zip(master.formula, master.label))
    lib_mass = np.array([m15.masa_de(elements(f)) for f in lib])
    order = np.argsort(lib_mass)
    lib, lib_mass = np.array(lib)[order], lib_mass[order]
    d, _ = mc.load_entries()
    cats = d.groupby("hill").CATEGORY.agg(lambda s: ";".join(sorted(set(s)))).to_dict()
    classes = d.groupby("hill").MAIN_CLASS.agg(lambda s: ";".join(sorted(set(s)))).to_dict()
    log(f"03 — CANDIDATE FORMULAS PER PEAK · parent {PARENT.name}")
    log(f"library: {len(lib):,} CHNOPS formulas (LIPID MAPS lipids + curated non-lipids); "
        f"LIPID MAPS formulas with categories: {len(cats):,}")

    cand_rows, per_peak = [], []
    for i, p in enumerate(peaks):
        mz = float(p[MZCOL])
        printed = p[FCOL]
        for wname, ppm in (("reported", reported_window(p[MZCOL], p["abs_ppm"])), ("typical", TOL_TYPICAL)):
            n_lib = n_enum = 0
            lm_cats, found_printed = set(), False
            for ion, add in ADD.items():
                M = mz + SIGN * E - add
                ppm_n = ppm * mz / M             # the window is ppm of the ion m/z; same width in Da on M
                lo = np.searchsorted(lib_mass, M * (1 - ppm_n * 1e-6))
                hi = np.searchsorted(lib_mass, M * (1 + ppm_n * 1e-6), side="right")
                in_lib = set(lib[lo:hi])
                enum = set(m15.enumerar_cerca(M, ppm_n, set()))
                for f in sorted(in_lib | enum):
                    src = label.get(f, "enumerated only")
                    c = cats.get(f, "")
                    if c:
                        lm_cats.update(c.split(";"))
                    found_printed |= (f == printed and ion == p["ion"])
                    cand_rows.append({"peak": i + 1, "table": p["table"], "compound": p["compound"],
                                      "printed_ion": p["ion"], "window": wname, "ppm": ppm, "ion": ion,
                                      "formula": f, "source": src, "lipidmaps_categories": c,
                                      "lipidmaps_classes": classes.get(f, ""),
                                      "is_printed": "yes" if f == printed and ion == p["ion"] else ""})
                n_lib += len(in_lib)
                n_enum += len(enum)
            per_peak.append({"peak": i + 1, "table": p["table"], "kind": p["kind"], "compound": p["compound"],
                             "printed_ion": p["ion"], "printed_formula": printed, "consistent": p.get("consistent", ""),
                             "window": wname, "ppm": ppm, "n_library": n_lib, "n_valid_chnops": n_enum,
                             "n_lipidmaps_categories": len(lm_cats),
                             "lipidmaps_categories": ";".join(sorted(lm_cats)),
                             "printed_formula_found": "yes" if found_printed else "no"})
    out = BASE / "data/derived"
    pd.DataFrame(cand_rows).to_csv(out / f"{TAG}candidates.csv", index=False)
    pp = pd.DataFrame(per_peak)
    pp.to_csv(out / f"{TAG}candidates_per_peak.csv", index=False)
    log(f"  peaks file {PEAKS.name}; polarity {POL}; typical window {TOL_TYPICAL:g} ppm")
    for wname in ("reported", "typical"):
        for kind in ("lipid", "unnamed", "pigment/other"):
            s = pp[(pp.window == wname) & (pp.kind == kind)]
            if not len(s):
                continue
            log(f"  {wname:8s} {kind:14s} peaks {len(s):2d}  library candidates (median) {s.n_library.median():5.0f}"
                f"  valid CHNOPS (median) {s.n_valid_chnops.median():6.0f}  LIPID MAPS categories (median) "
                f"{s.n_lipidmaps_categories.median():.0f}  printed formula found {(s.printed_formula_found == 'yes').sum()}")
    gl = pd.DataFrame(cand_rows)
    for code, name in (("GL05", "glycosyldiradylglycerols (MGDG, DGDG, SQDG)"), ("GL07", "betaine diradylglycerols (DGTS, DGTA)")):
        g = gl[(gl.window == "typical") & gl.lipidmaps_classes.str.contains(rf"\[{code}\]", regex=True)]
        log(f"  peaks with a {name} candidate (typical window): {g.peak.nunique()} "
            f"(of which assigned as lipids in the thesis: {g[g.peak.isin(pp[pp.kind == 'lipid'].peak)].peak.nunique()})")
    (BASE / f"results/{TAG}03_candidates.log").write_text("\n".join(log_lines) + "\n")


if __name__ == "__main__":
    main()
