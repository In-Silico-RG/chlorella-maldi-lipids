#!/usr/bin/env python3
"""
01f_extract_giraldo2020.py — Giraldo Dávila D (2020), MSc thesis, Universidad Industrial de Santander
(director M. Y. Combariza, co-director C. Blanco Tirado): "Extracción, caracterización y evaluación de
las propiedades emulsificantes de fosfolípidos presentes en el grano de Theobroma cacao L.".
Tables 1 and 2 (pp. 45-48): MALDI-TOF (Bruker Ultraflextreme, matrix DHB), positive ions, exact and
experimental m/z and error in ppm. Non-algal control set.

Table 1: TAGs of the cocoa lipid fractions (FL, F1, F2) and of sunflower oil (AG).
Table 2: PCs and LPCs of the cocoa phospholipid sub-fraction F3 (also found in soy and sunflower
lecithins, LS and LG, and in a PC standard).
Rows are transcribed below exactly as printed (pdftotext of the thesis PDF, kept outside git). The
neutral formula is generated from class and sum composition and checked against the printed exact
mass (±0.015 Da). One printed name does not match its mass: "PC (18:0, 18:0)" at m/z 784.582 is PC
34:0 [M+Na]+; the formula of the matching sum composition is given in formula_corrected and used.

Usage:  python3 scripts/01f_extract_giraldo2020.py
Output: data/derived/giraldo2020_peaks.csv + results/01f_extract_giraldo2020.log
"""
import csv
import re
from pathlib import Path

BASE = Path(__file__).resolve().parent.parent
MASS = {"C": 12.0, "H": 1.00782503207, "N": 14.0030740048, "O": 15.99491461956, "P": 30.97376163,
        "Na": 22.9897692809}
E = 0.00054857990946
ION = {"H": ("[M+H]+", MASS["H"]), "Na": ("[M+Na]+", MASS["Na"])}
# class: (C offset, H offset, other atoms) for sum composition n:d -> C(n+c) H(2n-2d+h) ...
RULES = {"PC": (8, 16, {"N": 1, "O": 8, "P": 1}), "LPC": (8, 18, {"N": 1, "O": 7, "P": 1}),
         "TAG": (3, 2, {"O": 6})}
# table, printed ion, exact m/z, experimental m/z, printed error (ppm), fractions, source material
ROWS = [
    ("Table 1", "[POP (16:0, 18:1, 16:0)+Na+]", "855.741", "855.745", "4.7", "FL, F1, F2", "cocoa"),
    ("Table 1", "[POS (16:0, 18:1, 18:0)+Na+]", "883.772", "883.777", "5.7", "FL, F1, F2", "cocoa"),
    ("Table 1", "[SOS (18:0, 18:1, 18:0)+Na+]", "911.803", "911.808", "5.5", "FL, F1, F2", "cocoa"),
    ("Table 1", "[OPL (18:1, 16:0, 18:2)+Na+]", "879.741", "879.743", "2.3", "AG", "sunflower oil"),
    ("Table 1", "[OLL (18:1, 18:2, 18:2)+Na+]", "903.741", "903.746", "5.5", "AG", "sunflower oil"),
    ("Table 1", "[OOL (18:1, 18:1, 18:2)+Na+]", "905.756", "905.758", "2.2", "AG", "sunflower oil"),
    ("Table 1", "[OOO (18:1, 18:1, 18:1)+Na+]", "907.772", "907.774", "2.2", "AG", "sunflower oil"),
    ("Table 2", "[LPC (16:0)+H+]", "496.339", "496.331", "16.1", "F3, LS, LG", "cocoa"),
    ("Table 2", "[LPC (18:1)+H+]", "522.355", "522.350", "9.6", "F3, LS, LG", "cocoa"),
    ("Table 2", "[PC (18:2, 16:0)+H+]", "758.569", "758.565", "5.3", "F3, LS, LG, PC", "cocoa"),
    ("Table 2", "[PC (18:1, 16:0)+H+]", "760.585", "760.580", "6.6", "F3, LS, LG, PC", "cocoa"),
    ("Table 2", "[PC (18:2, 16:0)+Na+]", "780.551", "780.561", "12.8", "F3, LS, LG, PC", "cocoa"),
    ("Table 2", "[PC (18:1, 16:0)+Na+]", "782.567", "782.560", "8.9", "F3, LS, LG, PC", "cocoa"),
    ("Table 2", "[PC (18:0, 18:0)+Na+]", "784.582", "784.582", "5.2", "F3, LS, LG, PC", "cocoa"),
    ("Table 2", "[PC (18:1, 18:0)+H+]", "788.616", "788.619", "3.8", "F3, LS, LG, PC", "cocoa"),
    ("Table 2", "[PC (18:0, 18:2)+H+]", "786.600", "786.608", "10.2", "F3, LS, LG, PC", "cocoa"),
    ("Table 2", "[PC (18:1, 18:0)+Na+]", "810.598", "810.591", "8.6", "F3, LS, LG, PC", "cocoa"),
]


def comp_of(cls, n, d):
    c0, h0, extra = RULES[cls]
    return {"C": n + c0, "H": 2 * n - 2 * d + h0, **extra}


def hill(comp):
    return "".join(f"{k}{comp[k] if comp[k] != 1 else ''}" for k in ["C", "H", "N", "O", "P"] if comp.get(k))


def mz_of(comp, add):
    return sum(MASS[k] * v for k, v in comp.items()) + add - E


def main():
    rows, log = [], ["01f — Giraldo Dávila 2020 (UIS MSc thesis), Tables 1-2, cocoa and sunflower oil, "
                     "MALDI-TOF (DHB), positive ions"]
    for i, (tab, printed, exact, exp, err, frac, src) in enumerate(ROWS, 1):
        m = re.match(r"\[(\w+) \(([\d:, ]+)\)\+(H|Na)\+\]", printed)
        name, chains, adduct = m.groups()
        acyls = [tuple(map(int, c.split(":"))) for c in chains.split(",")]
        n, d = sum(a for a, _ in acyls), sum(b for _, b in acyls)
        cls = "TAG" if len(acyls) == 3 else name
        ion, add = ION[adduct]
        comp = comp_of(cls, n, d)
        mz = mz_of(comp, add)
        ok = abs(mz - float(exact)) <= 0.015
        corrected = ""
        if not ok:                        # the sum composition of the same class that fits the printed exact mass
            fits = [(nn, dd) for nn in range(10, 70) for dd in range(0, 13)
                    if abs(mz_of(comp_of(cls, nn, dd), add) - float(exact)) <= 0.015]
            if len(fits) == 1:
                corrected = hill(comp_of(cls, *fits[0]))
                log.append(f"  printed name inconsistent: {printed} at {exact} -> {cls} {fits[0][0]}:{fits[0][1]} "
                           f"({corrected})")
        ppm = (float(exp) - float(exact)) / float(exact) * 1e6
        rows.append({"peak": i, "table": tab, "compound": f"{cls} {n}:{d}" if cls == "TAG" else f"{cls} {chains.replace(' ', '')}",
                     "printed_name": printed, "ion": ion, "mz_measured": exp, "mz_theoretical": exact,
                     "mz_from_formula": f"{mz:.4f}", "ppm_recomputed": f"{ppm:+.1f}", "abs_ppm": err,
                     "formula_printed": hill(comp), "formula": corrected or hill(comp),
                     "formula_corrected": corrected, "kind": "lipid",
                     "name_category": "Glycerolipids" if cls == "TAG" else "Glycerophospholipids",
                     "consistent": "yes" if ok else "NO", "fractions": frac, "material": src})
    with (BASE / "data/derived/giraldo2020_peaks.csv").open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    log.append(f"  rows {len(rows)}: TAG {sum(r['compound'].startswith('TAG') for r in rows)} "
               f"(cocoa {sum(r['compound'].startswith('TAG') and r['material'] == 'cocoa' for r in rows)}, "
               f"sunflower oil {sum(r['material'] == 'sunflower oil' for r in rows)}), "
               f"PC {sum(r['compound'].startswith('PC') for r in rows)}, LPC {sum(r['compound'].startswith('LPC') for r in rows)}")
    log.append(f"  printed exact mass consistent with the formula from the name (±0.015 Da): "
               f"{sum(r['consistent'] == 'yes' for r in rows)} of {len(rows)}")
    dev = [abs(float(r["ppm_recomputed"]) - (1 if float(r["ppm_recomputed"]) >= 0 else -1) * float(r["abs_ppm"]))
           for r in rows]
    log.append(f"  recomputed |error| vs printed error: max difference {max(dev):.1f} ppm "
               f"(printed values rounded; the printed m/z have 3 decimals)")
    for r in rows:
        log.append(f"    {r['peak']:2d} {r['compound']:16s} {r['ion']:8s} exp {r['mz_measured']}  exact {r['mz_theoretical']}"
                   f"  formula {r['mz_from_formula']}  printed {r['abs_ppm']:>5s} ppm  recomputed {r['ppm_recomputed']:>6s}"
                   f"  {r['formula']}  {r['consistent']}")
    t = "\n".join(log)
    (BASE / "results/01f_extract_giraldo2020.log").write_text(t + "\n")
    print(t)


if __name__ == "__main__":
    main()
