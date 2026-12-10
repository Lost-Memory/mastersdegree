# Changelog

## 2.0.1 — 2026-12-10

Corrections to the documentation of v2.0.0. Data and results are unchanged, and the code changes
only in two docstrings.

### Changed

- `article/README.md`, Section 6: the description of the two sessions of timed complete runs was
  corrected. Other computations ran on the workstation during both sessions; in session 1, heavier
  computations coincided with all runs for K = 13 and with the first 9 of the 11 configurations of
  K = 5 (until about 14:39), not only with part of them as stated in v2.0.0. The change between the
  two sessions is now given only for all eleven algorithms (a factor of at most 1.54 in the median
  time for K = 5); the bound given in v2.0.0 for a subset of eight configurations was removed, since
  six of those eight configurations also coincided with the heavier computations.
- Tables of the article are numbered in Arabic numerals, as printed in the article (Table 1 to
  Table 15), in `article/README.md`, `article/results/tables/README.md` and the docstrings of
  `article/code/python/smac_tempo.py` and `article/code/python/montar_tempo_final.py`.
- The 60 master–slave timing runs are described as recording their times and memory use but not
  their approximations in `README.md`, `article/README.md`, `CITATION.cff`, `.zenodo.json` and the
  2.0.0 entry of this file.
- `README.md`: list of versions; `CITATION.cff` and `.zenodo.json`: version 2.0.1 and a sentence on
  this version; `LICENSE-DATA.md`: the suggested attribution cites version 2.0.1.

## 2.0.0 — 2026-12-09

Accompanies the article "Multi-Child Differential Evolution for Low-Carbon Rare Earth Supplier
Selection: An Exact-Front Benchmark and Ablation Study" by M. Crepaldi da Silva,
G. A. Lovón Canchumani and R. C. Thom de Souza (IEEE Access, under review).

### Added

- `article/` (see `article/README.md`):
  - `article/exact/fronts/`: exact Pareto fronts for K = 1, …, 13 with the supplier assignment of
    every point, computed by the dynamic program, with its log and summary;
  - `article/exact/verification/`: the independent references (enumeration for K = 2, 3, 4; Pareto
    sums for K = 13; lexicographic MILP extremes for K = 2, …, 13), the brute-force cross-checks and
    the verification report;
  - `article/runs/`: the MATLAB checkpoints of every repeated run made for the article (comparison,
    factorial ablation and controls, multi-child, settings, encoding and repair experiments,
    repetitions with diagnostics, timed complete runs), the times of the other timing measurements
    and, in `article/runs/approximations/`, the approximation returned by every run of the quality
    experiments and of the timed complete runs, including the runs of the first version that are in
    `results/estatistica_out/` and `results/ablacao_out/`, as CSV. The 60 master–slave timing runs
    record their times and memory use but not their approximations; the single runs (MO-SMAC-PE,
    lexicographic local search, MILP and scoring rules) are in `results/` and
    `article/results/deterministic/`;
  - `article/results/`: indicators of all 4,200 runs, statistical tests, factorial analysis,
    deterministic baselines, consolidation, diagnostics, coverage by region, timing, the LaTeX
    tables and the figures;
  - `article/code/`: MATLAB code of the experiments, Python code of the analysis (with
    `article/code/python/reproduzir.sh`, which recomputes all Python results) and the code of the
    dynamic program and of its verification;
  - `article/configurations.csv`: configuration names of the checkpoints, article labels, repeated
    configurations and run counts.
- `code/matlab/Ablacao_REO_V6.m`: code of the multi-child ablation of the dissertation. In 35
  comment lines, accented letters and dashes that had been saved in a broken encoding (UTF-8 read as
  Windows-1252, for example `NÃºcleo` for `Núcleo`) were restored; the code is unchanged.
- `code/python/analise_ablacao.py`: analysis of that ablation in the dissertation (summaries,
  Friedman test and planned contrasts in `results/ablacao_out/_ablacao_*.csv`, and Figures 21 and 22
  of the dissertation, files `fig12_ablacao_msweep.png` and `fig13_ablacao_enxertos.png`); it writes
  to a separate output folder.
- `results/estatistica_out/ck_*.mat`: the 15 checkpoints of the 30-run study of the first version.
  The published CSV rounds the objective values to six decimals, which does not suffice to recompute
  purity and coverage.
- `results/ablacao_out/`: the 24 checkpoints, result tables and log of the multi-child ablation of
  the dissertation (local path in line 34 of `results/ablacao_out/ablacao_log.txt` replaced by
  `<local>`).
- `results/Fronteira_Pareto_MOSMAC_base5000.csv`, `results/Fronteira_Pareto_MOSMAC_k5_5000.csv`:
  MO-SMAC-PE approximations of the 5,000-evaluation runs used by the dissertation and the article.
- `results/mosmac_5000/base5000/` and `results/mosmac_5000/k5_5000/`: `runhistory.json` and
  `optimization.json` of those SMAC3 runs.
- `CHANGELOG.md`, `ERRATA.md`, `.zenodo.json`, `.gitattributes`.

### Changed (files of v1.0.0)

- `README.md`: rewritten for v2.0.0; statements contradicted by the article removed (see
  `ERRATA.md`).
- `CITATION.cff`: version 2.0.0, concept DOI, type software, licenses MIT and CC-BY-4.0, ORCID,
  new keywords and abstract, references to the article and to the dissertation.
- `LICENSE`: the note appended after the MIT text was moved to `README.md`; the MIT text is
  unchanged.
- `LICENSE-DATA.md`: attribution and DOI; scope extended to the results in `article/`.
- `data/DATA_DICTIONARY.md`: factual corrections (units, regions, column names of the 13 × 4 files,
  anchors, outliers, reference to the article).
- `code/README.md`: corrections (see `ERRATA.md`), the scripts added in v2.0.0 and pointer to
  `article/code/`.
- `code/python/requirements.txt`: SciPy added (imported by `code/python/testes_significancia.py`).
- `code/python/mosmac_reo.py`: replaced by the version that produced the 5,000-evaluation runs; the
  only functional difference is `overwrite=False`, which resumes an interrupted run.
- `code/python/testes_significancia.py`: line 26 only; the figure folder `FIGDIR`, which pointed to a
  folder of the first author's computer, is now the folder `figuras/` next to the script.
- `results/estatistica_out/estatistica_log.txt`: line 25 only; the local path prefix of the output
  folder was replaced by `<local>`.

All other files of v1.0.0 are unchanged.

## 1.0.0 — 2026-07-28

Material of the master's dissertation (GitHub tag `v1.0.0`, commit `0e286f6`): dataset, MATLAB
single-run benchmark and 30-run statistical study, Python metrics and significance tests, MO-SMAC-PE
script, results and figures.

The Zenodo record of v1 ('Master-Degree', DOI 10.5281/zenodo.21481074) archives an earlier state of
the repository without `results/estatistica_out` (commit `9586483` of 2026-07-21, which also lacks
`code/python/testes_significancia.py` and `figures/fig11_estatistica_boxplot.png`).
