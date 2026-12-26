#!/usr/bin/env python3
"""
01e_extract_li2022.py — Li, Stuart, Shanta, Pike and Cheng (2022), Chem. Res. Toxicol. 35:606
(doi:10.1021/acs.chemrestox.1c00397), Supporting Information Table S1: lipids of the green
microalga Selenastrum capricornutum (single cells on gold µchips), MALDI-TOF, positive ions.
SI: figshare 19362151 (CC BY-NC 4.0), saved in data/sources/external/figshare/19362151.pdf.

Rows give class (sum composition), ion, experimental m/z (2-4 decimals) and theoretical m/z.
A row with only a theoretical m/z is an alternative assignment of the experimental peak above
it (shared peak). The neutral formula is generated from class and sum composition and checked
against the theoretical m/z (±0.015 Da). Pigment rows are left out.

Usage:  python3 scripts/01e_extract_li2022.py
Output: data/derived/li2022_peaks.csv + results/01e_extract_li2022.log
"""
import csv
import re
import statistics as st
import subprocess
from pathlib import Path

BASE = Path(__file__).resolve().parent.parent
PDF = BASE / "data/sources/external/figshare/19362151.pdf"
MASS = {"C": 12.0, "H": 1.00782503207, "N": 14.0030740048, "O": 15.99491461956, "Na": 22.9897692809, "K": 38.96370668}
E = 0.00054857990946
RULES = {"DGDG": (15, 24, {"O": 15}), "MGDG": (9, 14, {"O": 10}), "TAG": (3, 2, {"O": 6}),
         "DGTS": (10, 17, {"N": 1, "O": 7}), "DAG": (3, 4, {"O": 5}), "SQDG": (9, 14, {"O": 12, "S": 1})}
MASS["S"] = 31.97207100
ION = {"[M+K+]": ("[M+K]+", MASS["K"]), "[M+Na+]": ("[M+Na]+", MASS["Na"]), "[M+H+]": ("[M+H]+", MASS["H"])}
ROW = re.compile(r"^\s*(?P<cls>DGDG|MGDG|TAG|DGTS|DAG|SQDG)\s*\((?P<n>\d+):(?P<d>\d+)\)\s*(?P<star>\*?)\s+"
                 r"(?P<add>\[M\+(?:K|Na|H)\+\])\s+(?P<a>\d{3}\.\d+)(?:\s+(?P<b>\d{3}\.\d+))?\s*$")


def main():
    txt = subprocess.run(["pdftotext", "-layout", str(PDF), "-"], capture_output=True, text=True).stdout
    i0 = txt.index("Table S1. A list of m/z value and assignment")
    txt = txt[i0:txt.index("Table S2. List of the 10 machine learning")]
    rows, last_exp, log = [], None, ["01e — Li et al. 2022 (Chem Res Toxicol), Table S1, Selenastrum capricornutum, MALDI-TOF positive ions"]
    for line in txt.split("\n"):
        m = ROW.match(line)
        if not m:
            continue
        if m.group("b"):
            exp, theo, shared = m.group("a"), m.group("b"), ""
            last_exp = exp
        else:
            exp, theo, shared = last_exp, m.group("a"), "yes"
            rows[-1]["shared_peak"] = "yes" if rows else ""
        cls, n, d = m.group("cls"), int(m.group("n")), int(m.group("d"))
        c0, h0, extra = RULES[cls]
        comp = {"C": n + c0, "H": 2 * n - 2 * d + h0, **extra}
        f = "".join(f"{k}{comp[k] if comp[k] != 1 else ''}" for k in ["C", "H", "N", "O", "S"] if comp.get(k))
        ion, add = ION[m.group("add")]
        mz = sum(MASS[k] * v for k, v in comp.items()) + add - E
        ppm = (float(exp) - mz) / mz * 1e6
        rows.append({"peak": len(rows) + 1, "table": "Table S1", "compound": f"{cls} {n}:{d}",
                     "msms_confirmed": "yes" if m.group("star") else "", "ion": ion, "mz_measured": exp,
                     "mz_theoretical": theo, "mz_from_formula": f"{mz:.4f}", "ppm_measured_vs_formula": f"{ppm:+.0f}",
                     "abs_ppm": f"{abs(ppm):.0f}", "formula": f, "kind": "lipid", "name_category": "Glycerolipids",
                     "consistent": "yes" if abs(mz - float(theo)) <= 0.015 else "NO", "shared_peak": shared})
    with (BASE / "data/derived/li2022_peaks.csv").open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    devs = [abs(float(r["ppm_measured_vs_formula"])) for r in rows]
    log.append(f"  assigned lipid rows {len(rows)} ({', '.join(f'{c} {sum(r['compound'].startswith(c + ' ') for r in rows)}' for c in RULES)}); "
               f"sharing a peak {sum(r['shared_peak'] == 'yes' for r in rows)}")
    log.append(f"  theoretical m/z consistent with the generated formula (±0.015 Da): {sum(r['consistent'] == 'yes' for r in rows)}")
    log.append(f"  |measured − formula| ppm: median {st.median(devs):.0f}, > 50 ppm {sum(x > 50 for x in devs)}, > 100 ppm {sum(x > 100 for x in devs)}")
    for r in rows:
        if r["consistent"] == "NO":
            log.append(f"    check: {r['compound']} {r['ion']} theoretical {r['mz_theoretical']} vs formula {r['mz_from_formula']}")
    t = "\n".join(log)
    (BASE / "results/01e_extract_li2022.log").write_text(t + "\n")
    print(t)


if __name__ == "__main__":
    main()
