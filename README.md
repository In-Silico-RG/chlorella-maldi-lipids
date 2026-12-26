# chlorella-maldi-lipids

What does the molecular formula alone support in the MALDI annotation of microalgal lipids?
The formula-only lipid classifier of
[lipid-formula-classifier](https://github.com/In-Silico-RG/lipid-formula-classifier) is applied
peak by peak to published peak tables: is the printed formula a lipid of the published category,
and how many other lipid formulas fit the same peak?

Authors: Edwin R. Buelvas and Aldo F. Combariza, Universidad de Sucre.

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

## Pipeline

Run from the repository root, in this order.

| Step | Script | What it does |
|---|---|---|
| 1 | `01_extract_peaks.py` | thesis Tables 3–5 → `claro_trillos_2023_peaks.csv` |
| 1b–1f | `01b`…`01f_extract_*.py` | Bianco, Krismer, Shanta, Li, cocoa → `<tag>peaks.csv`; formula generated from class and sum composition (Krismer: printed formula) and checked against the m/z |
| 2 | `02_check_formulas.py` | printed formula against printed m/z (thesis) → `peaks_checked.csv` |
| 3 | `03_candidates.py` | every neutral CHNOPS formula within the reported window and a typical window, for every usual MALDI ion |
| 4 | `04_classify.py` | classifier on every candidate; per-peak summary → `<tag>peaks_classified.csv` |
| 5 | `05_synthesis.py` | summary tables and figure → `results/05_*`, `figures/05_ambiguity.*` (pandas, matplotlib) |

Steps 3 and 4 need lipid-formula-classifier cloned next to this repository (or given with
`--parent=PATH`):

```bash
git clone https://github.com/In-Silico-RG/lipid-formula-classifier.git ../lipid-formula-classification
```

- its environment (`environment.yml`);
- for step 3, its `data/master.parquet` and LIPID MAPS file, rebuilt as described in its `data/README.md`;
- for step 4, `classifier/lipid_classifier.joblib` from its
  [v1.0.0 release](https://github.com/In-Silico-RG/lipid-formula-classifier/releases/tag/v1.0.0).

Steps 3–4 for the six sets under SLURM: `sbatch reproducibility/rerun_34.sbatch` (adjust the
partition and the environment path in the script; it expects the classifier repository at
`../lipid-formula-classification`, the folder name of the command above). One set alone:

```bash
python scripts/03_candidates.py --tag=bianco2024_ --peaks=data/derived/bianco2024_peaks.csv \
    --mzcol=mz_observed --formcol=formula --polarity=neg --typical=50
```

then the same options for `04_classify.py`. The large candidate files are not versioned.

## Layout

`scripts/` numbered steps · `data/derived/` tables written by the scripts · `results/` logs and
summary tables · `figures/` · `reproducibility/` job script.

## Licence

Code: MIT (`LICENSE`).

The supporting information of Shanta et al. 2020 (figshare 11971671) and Li et al. 2022
(figshare 19362151) is published under
[CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/). Tables derived from it are
**not under the MIT licence**; they keep CC BY-NC 4.0 (non-commercial use, with attribution):

- `data/derived/shanta2020_*.csv` and `data/derived/li2022_*.csv`;
- `results/01d_*`, `results/01e_*`, `results/shanta2020_*` and `results/li2022_*`;
- the Shanta 2020 and Li 2022 rows of `results/05_*`, and their points in `figures/05_ambiguity.*`.

The other source publications and theses keep their own terms.
