#!/usr/bin/env python3
"""
01d_extract_shanta2020.py — Shanta, Li, Stuart and Cheng (2020), Anal. Chem. 92:6213
(doi:10.1021/acs.analchem.9b05285), Supporting Information Table S1: lipids of Chlamydomonas
reinhardtii (single/few cells on gold µchips), MALDI-TOF (AB Sciex 5800, positive ions).
SI: figshare 11971671 (CC BY-NC 4.0), saved in data/sources/external/figshare/11971671.pdf.

Columns: species, adduct, calibrated (measured) m/z, theoretical m/z (2 decimals), reference
m/z and retention time (LC-MS, 4 decimals; ignored). When two species share one calibrated m/z
(an ambiguous peak) the value is printed on its own line between them; it is given to both.
The neutral formula is generated from class and sum composition and checked against the
theoretical m/z (tolerance 0.015 Da, the printed precision). The DAG/lyso block without
assignments and the pigments are left out.

Usage:  python3 scripts/01d_extract_shanta2020.py
Output: data/derived/shanta2020_peaks.csv + results/01d_extract_shanta2020.log
"""
import csv
import re
import subprocess
from pathlib import Path

BASE = Path(__file__).resolve().parent.parent
PDF = BASE / "data/sources/external/figshare/11971671.pdf"
MASS = {"C": 12.0, "H": 1.00782503207, "N": 14.0030740048, "O": 15.99491461956, "Na": 22.9897692809, "K": 38.96370668}
E = 0.00054857990946
RULES = {"DGDG": (15, 24, {"O": 15}), "MGDG": (9, 14, {"O": 10}), "TAG": (3, 2, {"O": 6}),
         "DGTS": (10, 17, {"N": 1, "O": 7}), "DAG": (3, 4, {"O": 5})}
ION = {"[M+K+]": ("[M+K]+", MASS["K"]), "[M+Na+]": ("[M+Na]+", MASS["Na"]), "[M+H+]": ("[M+H]+", MASS["H"]),
       "[M-CO2+H+]": ("[M-CO2+H]+", MASS["H"] - MASS["C"] - 2 * MASS["O"])}
SPECIES = re.compile(r"(?P<cls>DGDG|MGDG|TAG|DGTS|DAG)\s*\((?P<n>\d+):(?P<d>\d+)\)\s*(?P<star>\**)|(?P<pig>Chlorophyll)")


def formula(cls, n, d):
    c0, h0, extra = RULES[cls]
    comp = {"C": n + c0, "H": 2 * n - 2 * d + h0, **extra}
    return comp, "".join(f"{k}{comp[k] if comp[k] != 1 else ''}" for k in ["C", "H", "N", "O"] if comp.get(k))


def main():
    txt = subprocess.run(["pdftotext", "-layout", str(PDF), "-"], capture_output=True, text=True).stdout
    txt = txt[txt.index("Table S1 A list of lipids"):txt.index("DAG/Lyso-compounds")]
    # join split adducts ("[M-" / "CO2+H+]", "[M-" / "MG++3H+]") and normalise case
    txt = re.sub(r"\[M-\s*\n(.*?)\n\s*(CO2\+H\+\]|MG\+\+3H\+\])", lambda m: "[M-" + m.group(2) + "\n" + m.group(1), txt)
    txt = txt.replace("[M+k+]", "[M+K+]")
    recs, pending = [], None
    for line in txt.split("\n"):
        s = line.strip()
        if not s:
            continue
        m = SPECIES.search(line)
        add = re.search(r"\[M[^\]]*\]", line)
        nums = re.findall(r"(?<![\d.])(\d{3}\.\d{1,2})(?![\d])", line)   # ≤2 decimals: calibrated/theoretical
        if m:
            r = {"cls": m.group("cls") or "pigment", "n": m.group("n"), "d": m.group("d"),
                 "star": m.group("star") or "", "adduct": add.group(0) if add else "", "nums": nums}
            recs.append(r)
            if pending:                        # a shared calibrated value printed just above this species
                r["shared_above"] = pending
                pending = None
        elif add and recs and not recs[-1]["adduct"]:
            recs[-1]["adduct"] = add.group(0)
            recs[-1]["nums"] += nums
        elif re.fullmatch(r"\d{3}\.\d{1,2}", s):
            pending = s                        # lone calibrated value shared by the species above and below
            if recs and len(recs[-1]["nums"]) == 1:
                recs[-1]["shared_below"] = s
        elif nums and recs:
            recs[-1]["nums"] += nums
    rows, log = [], ["01d — Shanta et al. 2020 (Anal Chem), Table S1, C. reinhardtii, MALDI-TOF positive ions"]
    for i, r in enumerate(recs, 1):
        if r["cls"] == "pigment" or r["adduct"] not in ION:
            continue
        nums = r["nums"]
        ion, add = ION[r["adduct"]]
        comp, f = formula(r["cls"], int(r["n"]), int(r["d"]))
        mz = sum(MASS[k] * v for k, v in comp.items()) + add - E
        if not nums:
            continue                           # no m/z printed for this species (TAG 52:8, overprinted)
        if len(nums) >= 2:                     # the theoretical value is the one closer to the formula
            theo, cal = sorted(nums[:2], key=lambda x: abs(float(x) - mz))
            if abs(float(theo) - mz) > 0.015:  # neither value fits the formula: keep the printed order
                cal, theo = nums[0], nums[1]
        else:
            theo = nums[0]
            cal = r.get("shared_below") or r.get("shared_above") or ""
        ok = theo != "" and abs(mz - float(theo)) <= 0.015
        ppm = (float(cal) - mz) / mz * 1e6 if cal else float("nan")
        rows.append({"peak": len(rows) + 1, "table": "Table S1", "compound": f"{r['cls']} {r['n']}:{r['d']}",
                     "cid_confirmed": "yes" if r["star"] else "", "ion": ion, "mz_measured": cal,
                     "mz_theoretical": theo, "mz_from_formula": f"{mz:.4f}", "ppm_measured_vs_formula": f"{ppm:+.0f}",
                     "abs_ppm": f"{abs(ppm):.0f}" if cal else "", "formula": f, "kind": "lipid",
                     "name_category": "Glycerolipids", "consistent": "yes" if ok else "NO",
                     "shared_peak": "yes" if ("shared_below" in r or "shared_above" in r) else ""})
    with (BASE / "data/derived/shanta2020_peaks.csv").open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    import statistics as st
    meas = [r for r in rows if r["mz_measured"]]
    log.append(f"  assigned lipid rows {len(rows)} ({', '.join(f'{c} {sum(r['compound'].startswith(c) for r in rows)}' for c in RULES)}); "
               f"with a measured m/z {len(meas)}; sharing a peak with another assignment {sum(r['shared_peak'] == 'yes' for r in rows)}")
    log.append(f"  theoretical m/z consistent with the generated formula (±0.015 Da): {sum(r['consistent'] == 'yes' for r in rows)}")
    devs = [abs(float(r["ppm_measured_vs_formula"])) for r in meas]
    log.append(f"  |measured − formula| ppm: median {st.median(devs):.0f}, > 50 ppm {sum(d > 50 for d in devs)}, > 100 ppm {sum(d > 100 for d in devs)}")
    for r in rows:
        if r["consistent"] == "NO" or not r["mz_measured"]:
            log.append(f"    check: {r['compound']} {r['ion']} measured '{r['mz_measured']}' theoretical '{r['mz_theoretical']}' formula {r['mz_from_formula']}")
    t = "\n".join(log)
    (BASE / "results/01d_extract_shanta2020.log").write_text(t + "\n")
    print(t)


if __name__ == "__main__":
    main()
