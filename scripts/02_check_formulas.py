#!/usr/bin/env python3
"""
02_check_formulas.py — Is each printed formula consistent with the printed m/z?

For every peak of data/derived/claro_trillos_2023_peaks.csv, computes the m/z of the stated
ion from the printed molecular formula (monoisotopic masses, electron mass included) and
compares it with the calculated m/z printed in the thesis. Marks each peak as lipid or
pigment from the compound name.

Usage:  python3 scripts/02_check_formulas.py
Output: data/derived/peaks_checked.csv + results/02_check_formulas.log
"""
import csv
import re
from pathlib import Path

BASE = Path(__file__).resolve().parent.parent
MASS = {"C": 12.0, "H": 1.00782503207, "N": 14.0030740048, "O": 15.99491461956, "P": 30.97376163,
        "S": 31.97207100, "Mg": 23.9850417, "Na": 22.9897692809, "K": 38.96370668}
E = 0.00054857990946
ION = {"M+•": ({}, -E), "[M+H]+": ({"H": 1}, -E), "[M+Na]+": ({"Na": 1}, -E), "[M+K]+": ({"K": 1}, -E),
       "[M+NH4]+": ({"N": 1, "H": 4}, -E), "[M+H-H2O]+": ({"H": -1, "O": -1}, -E)}
LIPID = re.compile(r"^(TG|DG|MG|PA|PC|PE|PG|PS|PI|LPE|LPC|Cer|SQDG|MGDG|DGDG)\b")
assert abs(sum(n * MASS[e] for e, n in (("C", 18), ("H", 32), ("O", 2))) - 280.240230) < 1e-5  # C18H32O2


def parse(f):
    d = {}
    for el, n in re.findall(r"([A-Z][a-z]?)(\d*)", f):
        d[el] = d.get(el, 0) + int(n or 1)
    return d


def main():
    rows = list(csv.DictReader((BASE / "data/derived/claro_trillos_2023_peaks.csv").open()))
    out, log = [], []
    for r in rows:
        comp = parse(r["formula_printed"])
        add, e = ION[r["ion"]]
        for el, n in add.items():
            comp[el] = comp.get(el, 0) + n
        mz = sum(MASS[el] * n for el, n in comp.items()) + e
        diff = float(r["mz_calculated"]) - mz
        r.update({"kind": "lipid" if LIPID.match(r["compound"]) else ("unnamed" if r["compound"] == "(unnamed)" else "pigment/other"),
                  "mz_from_formula": f"{mz:.4f}", "diff_Da": f"{diff:+.4f}",
                  "consistent": "yes" if abs(diff) < 0.01 else "NO"})
        out.append(r)
    with (BASE / "data/derived/peaks_checked.csv").open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0]))
        w.writeheader()
        w.writerows(out)
    log.append("02 — printed m/z vs m/z computed from the printed formula (|diff| < 0.01 Da = consistent)")
    for k in ("lipid", "pigment/other", "unnamed"):
        sub = [r for r in out if r["kind"] == k]
        log.append(f"  {k:14s} {len(sub):3d} peaks; inconsistent {sum(r['consistent'] == 'NO' for r in sub)}")
    log.append("  inconsistent peaks:")
    for r in out:
        if r["consistent"] == "NO":
            log.append(f"    {r['table']}  {r['compound']:22s} {r['ion']:11s} printed {r['mz_calculated']:>9s}  "
                       f"from formula {r['mz_from_formula']:>10s}  ({r['diff_Da']} Da)  {r['formula_printed']}")
    text = "\n".join(log)
    (BASE / "results/02_check_formulas.log").write_text(text + "\n")
    print(text)


if __name__ == "__main__":
    main()
