#!/usr/bin/env python3
"""
01_extract_peaks.py — Peak tables of Claro Trillos (2023, UIS thesis), Tables 3-5.

Reads the text layer of the thesis PDF (pdftotext -layout) and writes one row per assigned
MALDI-TOF peak: extraction method (table), compound, ion, calculated m/z of the assigned ion,
|Δppm|, S/N, molecular formula as printed. The m/z column of the thesis is the CALCULATED
mass of the assigned ion ("Masa calculada"), not the measured one; the measured value lies
within ±Δppm of it (sign not reported).

Usage:  python3 scripts/01_extract_peaks.py
Output: data/derived/claro_trillos_2023_peaks.csv
"""
import csv
import re
import subprocess
from pathlib import Path

BASE = Path(__file__).resolve().parent.parent
PDF = BASE / "data/sources/Claro_Trillos_2023_pigmentos_lipofilicos_Cvulgaris_MALDI_UIS.pdf"
OUT = BASE / "data/derived/claro_trillos_2023_peaks.csv"
TABLES = {"Tabla 3": "UAE (ultrasound)", "Tabla 4": "SFE (supercritical CO2)", "Tabla 5": "Soxhlet"}
ROW = re.compile(r"^\s*(?P<name>.*?)\s+(?P<ion>\[M[^\]]*\]?\+?|M\+?•?|M|\[M \+ H -)?\s*"
                 r"(?P<mz>\d{3},\d{3})\s+(?P<ppm>\d+(?:,\d+)?)\s+(?P<sn>\d+(?:,\d+)?)\s+(?P<formula>C\d+[A-Za-z0-9]*)\s*$")


def ion_of(raw, prev, nxt):
    raw = (raw or "").replace(" ", "")
    if raw.startswith("[M+H-") or "[M+H-" in prev.replace(" ", ""):
        return "[M+H-H2O]+"                      # printed "[M + H - 18]+"
    if raw in ("[M+", "") and "NH4" in nxt:
        return "[M+NH4]+"
    m = re.match(r"\[M\+(Na|H|K|NH4)\]?\+?", raw)
    if m:
        return f"[M+{m.group(1)}]+"
    if raw.startswith("M"):
        return "M+•"
    return raw or "?"


def main():
    text = subprocess.run(["pdftotext", "-layout", str(PDF), "-"], capture_output=True, text=True).stdout
    lines = text.split("\n")
    starts = {}
    for i, l in enumerate(lines):
        s = l.strip()
        if s in TABLES and i > 500:              # skip the list of tables at the front
            starts[s] = i
    order = sorted(starts.items(), key=lambda kv: kv[1])
    rows = []
    for k, (tab, i0) in enumerate(order):
        i1 = order[k + 1][1] if k + 1 < len(order) else i0 + 200
        for i in range(i0, i1):
            m = ROW.match(lines[i])
            if not m or "Compuesto" in lines[i]:
                continue
            name, ion_raw = m.group("name").strip(), m.group("ion")
            g = re.search(r"\s*(\[M \+ (?:Na|H|K|NH4)\]\+?|M\+•)$", name) if not ion_raw else None
            if g:                                 # ion printed glued to the name, or name missing
                ion_raw, name = g.group(1), name[:g.start()].strip()
            rows.append({"table": tab, "extraction": TABLES[tab], "compound": name or "(unnamed)",
                         "ion": ion_of(ion_raw, lines[i - 1], lines[i + 1] if i + 1 < len(lines) else ""),
                         "mz_calculated": m.group("mz").replace(",", "."),
                         "abs_ppm": m.group("ppm").replace(",", "."),
                         "sn": m.group("sn").replace(",", "."),
                         "formula_printed": m.group("formula")})
    OUT.parent.mkdir(parents=True, exist_ok=True)
    with OUT.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print(f"{len(rows)} peaks -> {OUT.relative_to(BASE)}")
    for t in TABLES:
        print(f"  {t}: {sum(r['table'] == t for r in rows)}")


if __name__ == "__main__":
    main()
