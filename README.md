# chlorella-maldi-lipids

What does the molecular formula alone support in the MALDI annotation of microalgal lipids?
Published peak tables are examined peak by peak: does the published formula lie within the
accuracy of the instrument, does a model that never saw it give the published lipid category,
and which other formulas fit the same peak?

Authors: Edwin R. Buelvas and Aldo F. Combariza, Universidad de Sucre.

## Results

| | Result |
|---|---|
| Printed formulas recovered within the instrument window | 129 of 259 (strict 90, lenient 182) |
| Published category given by the held-out model | 234 of 260 assignments; 142 of 163 formulas |
| Assignments to other classes that also fit a galactolipid, SQDG or betaine lipid | 9 of 168 with an expected ion; 27 with any ion |
| Candidates accepted as lipids per peak (median) | 1 (FT-ICR), 12 to 30.5 (TOF) |
| Cocoa and sunflower-oil control | 16 of 16 recovered and of the published category |

A candidate is a formula, not an identification.

## Data

| Set | Organism | Instrument | Source |
|---|---|---|---|
| Calderón 2024 | *Chlorella vulgaris* | MALDI-TOF, DCTB, + | Calderón-Vergara et al., *Anal. Methods* 2024, 16, 5652; peak tables from Claro Trillos 2023 (UIS undergraduate thesis), Tables 3–5 |
| Bianco 2024 | *C. vulgaris* | MALDI-TOF, DAN/9AA, − | *Int. J. Mol. Sci.* 2024, 25, 5919, Table S2 |
| Krismer 2015 | *Chlamydomonas reinhardtii*, single cells | MALDI-FT-ICR, DHB, + | *Appl. Environ. Microbiol.* 2015, 81, 5546, Table S2 |
| Shanta 2020 | *C. reinhardtii*, few cells | MALDI-TOF, + | *Anal. Chem.* 2020, 92, 6213, Table S1 |
| Li 2022 | *Selenastrum capricornutum*, single cells | MALDI-TOF, + | *Chem. Res. Toxicol.* 2022, 35, 606, Table S1 |
| Control | *Theobroma cacao* (bean, butter), sunflower oil | MALDI-TOF, DHB, + | Giraldo Dávila 2020 (UIS MSc thesis), Tables 1–2 |

The source files are **not included** (copyright):

- `01`, `01b`, `01d` and `01e` read the source PDFs (or text extracted from them), expected under
  `data/sources/` at the paths given at the top of each script.
- `01c` reads a transcription of the Krismer table, which is **not included**.
- `01f` holds the transcribed rows of its two tables inside the script.

The peak tables these steps produce are in `data/derived/`, so steps 2–5 do not need the sources.

## Protocol

- **Windows** fixed by instrument type, never by the error of an assignment: reflectron TOF
  ±20 ppm (strict ±10, lenient ±50); FT-ICR ±2 ppm (±1, ±5); plus half a unit of the last
  printed decimal of the m/z. No recalibration. Sources: Edmondson and Russell 1996
  (10.1016/1044-0305(96)00027-X), Gobom et al. 2002 (10.1021/ac011203o), Marshall and
  Hendrickson 2008 (10.1146/annurev.anchem.1.031207.112945). Not blind: the errors of the
  tables were known when the windows were chosen.
- **Ions:** [M+H]+, [M+Na]+, [M+K]+ (also M+• with DCTB); [M−H]−, M−• in negative mode.
- **Candidates:** every CHNOPS formula in the window (C ≤ 120, N ≤ 6, O ≤ 30, P ≤ 3, S ≤ 3)
  plus the library of the classifier, filtered by the element rules of Kind and Fiehn 2007
  (10.1186/1471-2105-8-105).
- **Held-out model:** the category random forest of the classifier, trained without any formula
  published in the six tables (nor their isomers).
- **Calderón 2024** prints calculated m/z and unsigned error; both signs are reconstructed and
  candidate counts are their mean.
- **Post hoc** (step 4, added after the results of step 3): expected ions per lipid class,
  exclusion of formulas the source assigns to the same peak, recovery without the rounding
  allowance, Li 2022 decimals row by row (use `results/04_*` for recovery and candidates),
  split by published MS/MS support (`data/source_evidence.csv`).

## Pipeline

Run from the repository root, in this order.

| Step | Script | What it does |
|---|---|---|
| 1 | `01_extract_peaks.py` | thesis Tables 3–5 → `claro_trillos_2023_peaks.csv` |
| 1b–1f | `01b`…`01f_extract_*.py` | Bianco, Krismer, Shanta, Li, cocoa → `<tag>peaks.csv` |
| 2 | `02_check_formulas.py` | printed formula against printed m/z (thesis) → `peaks_checked.csv` |
| 3 | `03_reanalysis.py` | fixed windows, candidates, held-out model → `results/03_*` |
| 4 | `04_sensitivity.py` | post hoc sensitivity analyses → `results/04_*` |
| 5 | `05_figure.py` | candidates against window width → `figures/05_candidates.*` |

Steps 3 and 4 need
[lipid-formula-classifier](https://github.com/In-Silico-RG/lipid-formula-classifier) cloned next
to this repository (or given with `--parent=PATH`):

```bash
git clone https://github.com/In-Silico-RG/lipid-formula-classifier.git ../lipid-formula-classification
```

- its environment (`environment.yml`);
- its `data/master.parquet` and LIPID MAPS table, rebuilt as described in its `data/README.md`;
- `classifier/lipid_classifier.joblib` from its
  [v1.0.0 release](https://github.com/In-Silico-RG/lipid-formula-classifier/releases/tag/v1.0.0).

Under SLURM: `sbatch reproducibility/reanalysis.sbatch`.

## Layout

`scripts/` numbered steps · `data/` peak tables and fragmentation evidence · `results/` logs and
tables · `figures/` · `reproducibility/` job script.

## Licence

Code: MIT (`LICENSE`).

The supporting information of Shanta et al. 2020 (figshare 11971671) and Li et al. 2022
(figshare 19362151) is published under
[CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/). Tables derived from it are
**not under the MIT licence**; they keep CC BY-NC 4.0 (non-commercial use, with attribution):

- `data/derived/shanta2020_*.csv` and `data/derived/li2022_*.csv`;
- `results/01d_*` and `results/01e_*`;
- the Shanta 2020 and Li 2022 rows of `results/03_*` and `results/04_*`, and their points in
  `figures/05_candidates.*`.

The other source publications and theses keep their own terms.
