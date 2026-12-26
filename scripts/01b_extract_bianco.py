#!/usr/bin/env python3
"""
01b_extract_bianco.py — Peak table of Bianco et al. (2024), Table S2 (Chlorella vulgaris).

Bianco M, Ventura G, Coniglio D, Monopoli A, Losito I, Cataldi TRI, Calvano CD, Int. J. Mol.
Sci. 2024, 25, 5919 (doi:10.3390/ijms25115919), Supplementary Table S2: MALDI-TOF, DAN/9AA
binary matrix, negative ions. Columns: observed m/z (2 decimals), theoretical m/z, error
(ppm), suggested identification at sum-composition level, e.g. [PG 34:1 – H]−. Rows without an
observed m/z are alternative assignments of the peak above.

The neutral formula is generated from class and sum composition with standard head-group rules
and checked against the theoretical m/z of the table ([M−H]−: M − H + e).

Usage:  python3 scripts/01b_extract_bianco.py
Output: data/derived/bianco2024_peaks.csv + results/01b_extract_bianco.log
"""
import csv
import re
from pathlib import Path

BASE = Path(__file__).resolve().parent.parent
SRC = BASE / "data/sources/external/Bianco2024_IJMS/s1.txt"
OUT = BASE / "data/derived/bianco2024_peaks.csv"
MASS = {"C": 12.0, "H": 1.00782503207, "N": 14.0030740048, "O": 15.99491461956, "P": 30.97376163, "S": 31.97207100}
E = 0.00054857990946
# class: (C offset, H offset, extra atoms) for sum composition n:d -> C(n+c) H(2n-2d+h) + extra
RULES = {"FA": (0, 0, {"O": 2}), "MG": (3, 6, {"O": 4}), "DG": (3, 4, {"O": 5}),
         "LPA": (3, 7, {"O": 7, "P": 1}), "LPG": (6, 13, {"O": 9, "P": 1}), "LPI": (9, 17, {"O": 12, "P": 1}),
         "LPE": (5, 12, {"N": 1, "O": 7, "P": 1}), "SQMG": (9, 16, {"O": 11, "S": 1}),
         "PA": (3, 5, {"O": 8, "P": 1}), "PE": (5, 10, {"N": 1, "O": 8, "P": 1}), "PG": (6, 11, {"O": 10, "P": 1}),
         "PI": (9, 15, {"O": 13, "P": 1}), "MGDG": (9, 14, {"O": 10}), "DGDG": (15, 24, {"O": 15}),
         "SQDG": (9, 14, {"O": 12, "S": 1}), "NAPE": (5, 8, {"N": 1, "O": 9, "P": 1})}
CATEGORY = {"FA": "Fatty Acyls", "MG": "Glycerolipids", "DG": "Glycerolipids", "MGDG": "Glycerolipids",
            "DGDG": "Glycerolipids", "SQDG": "Glycerolipids", "SQMG": "Glycerolipids"}
ID = re.compile(r"\[\s*(?P<cls>[A-Z]+)\s+(?P<n>\d+):(?P<d>\d+)(?:;(?P<ox>\d+))?\s*[–-]\s*H\s*\]")


def formula(cls, n, d, ox):
    c0, h0, extra = RULES[cls]
    comp = {"C": n + c0, "H": 2 * n - 2 * d + h0, **extra}
    comp["O"] = comp.get("O", 0) + ox
    order = ["C", "H"] + sorted(k for k in comp if k not in "CH")
    return comp, "".join(f"{k}{comp[k] if comp[k] != 1 else ''}" for k in order if comp[k])


def main():
    lines = SRC.read_text().split("\n")
    i0 = next(i for i, l in enumerate(lines) if l.strip().startswith("Table S2."))
    i1 = next(i for i, l in enumerate(lines) if l.strip().startswith("Table S3."))
    rows, log, last_obs, peak = [], [], None, 0
    for l in lines[i0:i1]:
        m = re.match(r"^\s*(?P<obs>\d{3}\.\d{2})?\s+(?P<theo>\d{3}\.\d{3})\s+(?P<ppm>-?\d+)\s+(?P<id>.+?)\s*$", l)
        if not m:
            continue
        if m.group("obs"):
            last_obs, peak, alt = m.group("obs"), peak + 1, 0
        else:
            alt += 1
        ident = m.group("id").replace("―", "-").strip()
        g = ID.search(ident)
        r = {"peak_group": peak, "alternative": alt, "table": "Table S2", "compound": ident, "ion": "[M-H]-",
             "mz_observed": last_obs, "mz_theoretical": m.group("theo"), "ppm_reported": m.group("ppm"),
             "abs_ppm": str(abs(int(m.group("ppm")))), "class": "", "formula": "", "kind": "pigment/other",
             "name_category": "", "consistent": ""}
        if g and g.group("cls") in RULES:
            cls, n, d, ox = g.group("cls"), int(g.group("n")), int(g.group("d")), int(g.group("ox") or 0)
            comp, f = formula(cls, n, d, ox)
            mz = sum(MASS[k] * v for k, v in comp.items()) - MASS["H"] + E
            ok = abs(mz - float(m.group("theo"))) < 0.0015
            r.update({"class": cls, "formula": f, "kind": "lipid", "consistent": "yes" if ok else "NO",
                      "name_category": CATEGORY.get(cls, "Glycerophospholipids"),
                      "mz_from_formula": f"{mz:.4f}"})
        elif g:
            r.update({"class": g.group("cls"), "kind": "lipid (class not handled)"})
        rows.append(r)
    keys = sorted({k for r in rows for k in r}, key=lambda k: list(rows[0]).index(k) if k in rows[0] else 99)
    with OUT.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=keys)
        w.writeheader()
        w.writerows(rows)
    lip = [r for r in rows if r["kind"] == "lipid"]
    log.append("01b — Bianco et al. 2024, Table S2 (Chlorella vulgaris, MALDI-TOF, DAN/9AA, negative ions)")
    log.append(f"  rows {len(rows)} (peaks {peak}; alternative assignments {sum(r['alternative'] > 0 for r in rows)})")
    log.append(f"  lipid rows with generated formula {len(lip)}; consistent with the theoretical m/z (<0.0015 Da) "
               f"{sum(r['consistent'] == 'yes' for r in lip)}")
    log.append("  classes: " + ", ".join(f"{c} {sum(r['class'] == c for r in lip)}" for c in sorted({r['class'] for r in lip})))
    for r in rows:
        if r["kind"] != "lipid" or r["consistent"] == "NO":
            log.append(f"    not used/inconsistent: peak {r['peak_group']} {r['compound']} {r.get('mz_from_formula', '')} vs {r['mz_theoretical']}")
    txt = "\n".join(log)
    (BASE / "results/01b_extract_bianco.log").write_text(txt + "\n")
    print(txt)


if __name__ == "__main__":
    main()
