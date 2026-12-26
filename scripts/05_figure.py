#!/usr/bin/env python3
"""
05_figure.py — Median number of candidate formulas accepted as lipids per peak against the
half-width of the search window (results/04_rows.csv).

Usage (repository root):  python scripts/05_figure.py        (needs pandas and matplotlib only)
Output: figures/05_candidates.{pdf,png}
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

BASE = Path(__file__).resolve().parent.parent
r = pd.read_csv(BASE / "results/04_rows.csv")
r = r[r.searchable]
# study, label, (strict, primary, lenient) half-widths in ppm, colour, marker
SETS = [("Calderon 2024", "Calderón 2024", (10, 20, 50), "#2b6cb0", "o"),
        ("Bianco 2024", "Bianco 2024", (10, 20, 50), "#c05621", "s"),
        ("Krismer 2015", "Krismer 2015", (1, 2, 5), "#2f855a", "^"),
        ("Shanta 2020", "Shanta 2020", (10, 20, 50), "#805ad5", "D"),
        ("Li 2022", "Li 2022", (10, 20, 50), "#b7791f", "v"),
        ("cocoa control", "cocoa control", (10, 20, 50), "#4a5568", "x")]
fig, ax = plt.subplots(figsize=(3.5, 2.8), layout="constrained")
for name, label, win, colour, marker in SETS:
    s = r[r.study == name]
    ax.plot(win, [s[f"n_accepted_{lv}"].median() for lv in ("strict", "primary", "lenient")],
            color=colour, marker=marker, ms=4, lw=1.2, label=label)
ax.set_xscale("log")
ax.set_yscale("log")
ax.set_xticks([1, 2, 5, 10, 20, 50], ["1", "2", "5", "10", "20", "50"])
ax.set_yticks([1, 2, 5, 10, 20, 50], ["1", "2", "5", "10", "20", "50"])
ax.set_xlabel("window half-width (± ppm)")
ax.set_ylabel("accepted candidates (median)")
ax.grid(color="#e5e5e5", lw=0.6)
ax.legend(fontsize=6.5, frameon=False, loc="upper left")
(BASE / "figures").mkdir(exist_ok=True)
out = [BASE / f"figures/05_candidates.{e}" for e in ("pdf", "png")]
for f in out:
    fig.savefig(f, dpi=300)
