#!/usr/bin/env python3
"""
01c_extract_krismer2015.py — Krismer et al. (2015) Table S2 (Chlamydomonas reinhardtii, single cells,
MALDI-FT-ICR, DHB, positive ions) to the common peak format, with formula checks.

Input:  data/sources/external/Krismer2015_AEM/table_s2_transcribed.csv (transcription, see its header)
Ions:   "+ Na+" -> [M+Na]+, "+ K+" -> [M+K]+, DGTS and pigments -> [M+H]+ (consistent with the masses).
Each printed formula is checked against the measured m/z; for rows where the printed formula is
wrong (two cases) the corrected formula is given in formula_corrected and used downstream.
Output: data/derived/krismer2015_peaks.csv + results/01c_extract_krismer2015.log
"""
import csv
import re
from pathlib import Path

BASE = Path(__file__).resolve().parent.parent
SRC = BASE / "data/sources/external/Krismer2015_AEM/table_s2_transcribed.csv"
MASS = {"C": 12.0, "H": 1.00782503207, "N": 14.0030740048, "O": 15.99491461956, "Na": 22.9897692809, "K": 38.96370668}
E = 0.00054857990946
ADD = {"[M+H]+": MASS["H"], "[M+Na]+": MASS["Na"], "[M+K]+": MASS["K"]}
FIX = {"DGTS (36:3)": "C46H83NO7", "Carotenoid (Canthaxanthin)": "C40H52O2"}   # printed formulas inconsistent with the class/mass


def mass(f):
    return sum(MASS[e] * int(n or 1) for e, n in re.findall(r"([A-Z][a-z]?)(\d*)", f))


def main():
    rows = [r for r in csv.DictReader(l for l in SRC.open() if not l.startswith("#"))]
    out, log = [], ["01c — Krismer et al. 2015, Table S2 (C. reinhardtii single cells, MALDI-FT-ICR, DHB)"]
    for i, r in enumerate(rows, 1):
        c = r["compound"]
        ion = "[M+Na]+" if "Na+" in c else "[M+K]+" if "K+" in c else "[M+H]+"
        name = re.sub(r"\s*\+\s*(Na|K)\+$", "", c).strip()
        f = FIX.get(name, r["formula_printed"])
        mz = mass(f) + ADD[ion] - E
        ppm = (float(r["mz_measured"]) - mz) / mz * 1e6
        cls = re.match(r"(MGDG|DGDG|DGTS)", name)
        out.append({"peak": i, "table": "Table S2", "compound": name, "ion": ion,
                    "mz_measured": r["mz_measured"], "abs_ppm": r["ppm_printed"],
                    "formula_printed": r["formula_printed"], "formula": f,
                    "kind": "lipid" if cls else "pigment/other",
                    "name_category": "Glycerolipids" if cls else "",
                    "ppm_recomputed": f"{ppm:+.2f}", "consistent": "yes" if abs(ppm) < 2 else "NO",
                    "formula_corrected": "yes" if name in FIX else ""})
    with (BASE / "data/derived/krismer2015_peaks.csv").open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0]))
        w.writeheader()
        w.writerows(out)
    log.append(f"  rows {len(out)}; lipids {sum(r['kind'] == 'lipid' for r in out)}; "
               f"consistent (|ppm| < 2 with the formula used) {sum(r['consistent'] == 'yes' for r in out)}")
    for r in out:
        log.append(f"    {r['compound']:38s} {r['ion']:8s} {r['formula']:12s} {r['ppm_recomputed']:>7s} ppm"
                   + ("  (printed formula corrected)" if r["formula_corrected"] else ""))
    txt = "\n".join(log)
    (BASE / "results/01c_extract_krismer2015.log").write_text(txt + "\n")
    print(txt)


if __name__ == "__main__":
    main()
