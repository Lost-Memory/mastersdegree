# Code of the first version (dissertation, v1.0.0)

This folder holds the code of the first version. The code of the article (v2.0.0) is in
`article/code/`; see `article/README.md`. Defects of the first version are listed in `ERRATA.md`.
Paths are given from the root of the repository.

## MATLAB (`code/matlab/`)

Requires MATLAB with the Parallel Computing, Optimization and Statistics toolboxes.
Run from a folder that contains `Custos.csv` and `GWP.csv` (copy them from `data/`).

### `code/matlab/Master_Optimizer_REO_V5_MC.m` — single-run benchmark
Runs the comparative benchmark of all techniques in both regimes.
- Constraint knob **`K_MAX`** (line 31): `inf` (or ≥13) → unconstrained
  (separable) regime; an integer 2..13 → consolidation to at most K distinct
  suppliers. The published results cover the unconstrained regime and K = 5.
- Headless mode (for `matlab -batch`): environment variables `HEADLESS=1`,
  `KMAX=<n|inf>`, `TECHS=<comma-list>` skip the GUI.
- Output: `Fronteira_Pareto_Global.xlsx` (unconstrained) or
  `Fronteira_Pareto_Global_K<K>.xlsx` (constrained), with the columns
  `Algoritmo, Custo_Total, Impacto_Ambiental, Tempo_Total_Segundos,
  Num_Fornecedores_Distintos, Selecao_Fornecedores`.
- The labels "MOEA/D-AV" and "MOEA/D-STN" denote standard MOEA/D runs, "Branch and Bound" and
  "Relax. Lagrangiana" repeat the decomposition, and "Lexicografico" is a stochastic local search
  (`ERRATA.md`, items 1, 3 and 4).

### `code/matlab/Estatistica_REO_V5.m` — statistical-validation harness
Runs the main stochastic techniques of the first version (MO-MC-SHADE, MO-MCDE, NSGA-II, MOEA/D
under the label MOEA/D-AV, and MOPSO) **30 times** (fixed seeds) for each K ∈ {2, 5, 13}, saving
every run's final Pareto front. The MOPSO of this harness has the repository and budget defects of
`ERRATA.md`, item 2. Just run:
```matlab
>> Estatistica_REO_V5
```
- **Resumable:** each (K, technique) pair is a `.mat` checkpoint in an `estatistica_out/` folder
  created in the current folder; re-running skips finished pairs. The 15 checkpoints of the
  published study are in `results/estatistica_out/` (added in v2.0.0).
- One technique at a time, its 30 seeds in `parfor` on a bounded pool; uses vectorised
  dominance/non-dominated sorting.
- Output: `estatistica_out/estatistica_resultados.csv` (one row per solution:
  `K, Algoritmo, Rep, Custo_Total, Impacto_Ambiental, Tempo_Total_Segundos`), with six decimals,
  and the log `estatistica_out/estatistica_log.txt`. In line 25 of the published log
  (`results/estatistica_out/estatistica_log.txt`), the local path prefix of the output folder was
  replaced by `<local>` in v2.0.0; nothing else was changed.
- Test overrides (do **not** use for the final run): env `ESTAT_NSEEDS`,
  `ESTAT_KLIST`, `ESTAT_TECHS`, `ESTAT_MAXIT`.

### `code/matlab/Ablacao_REO_V6.m` — multi-child ablation of the dissertation (added in v2.0.0)
Runs the multi-child ablation (GDE3, MO-MC-SHADE with M = 1, 2, 8, MO-MCDE with M = 1,
MC-NSGA-II with M = 1 and 4, MC-MOPSO) 30 times for each K ∈ {2, 5, 13}. Its checkpoints,
`ablacao_resultados.csv` and log are in `results/ablacao_out/`; the tests of the dissertation on
these runs are computed by `code/python/analise_ablacao.py`. The article reuses all of them except
MC-MOPSO, which is built on the defective MOPSO of the first version.

## Python (`code/python/`)

```bash
pip install -r code/python/requirements.txt
```

### `code/python/analise_v5.py` — exact front + quality indicators
Recomputes the exact unconstrained Pareto front by decomposition (Minkowski sum of per-input local
fronts with dominance pruning) and computes HV / IGD / GD / purity against it, for a
given benchmark `.xlsx` (and optionally a MO-SMAC CSV). All files, including `--out`, are taken
relative to the folder of the script, so copy `Custos.csv`, `GWP.csv` (from `data/`) and the results
files (from `results/`) into `code/python/` first; then, from the repository root:
```bash
python code/python/analise_v5.py --xlsx Fronteira_Pareto_Global.xlsx \
       --smac Fronteira_Pareto_MOSMAC_base.csv --out _metricas_v5.csv
```
Purity is computed by matching points after rounding cost to 0.01 and GWP to 0.0001
(`ERRATA.md`, item 10).

### `code/python/analise_k5_run1.py` — restricted-regime metrics (single run)
Computes the K = 5 indicators for the recent techniques using one run each, with the MO-SMAC-PE
front of 500 evaluations (`Fronteira_Pareto_MOSMAC_k5.csv`). It reads `Custos.csv`, `GWP.csv`,
`Fronteira_Pareto_Global_K5.xlsx` and `Fronteira_Pareto_MOSMAC_k5.csv` from the folder of the script
(copy them from `data/` and `results/`) and writes `_metricas_k5_run1.csv` there. The indicators are
normalized by the unconstrained exact front (`ERRATA.md`, item 5).

### `code/python/testes_significancia.py` — significance tests over the 30 runs
Consumes `estatistica_out/estatistica_resultados.csv` (produced by
`code/matlab/Estatistica_REO_V5.m`, in an `estatistica_out/` folder next to the script), with
`Custos.csv` and `GWP.csv` next to the script, and computes, per K: the Friedman omnibus test, the
paired Wilcoxon signed-rank post-hoc with Holm–Bonferroni correction, and the Nemenyi
critical-difference ranks. The design is paired because all techniques share the same seeds (common
random numbers). The hypervolume is normalized by the unconstrained exact front for every K
(`ERRATA.md`, item 5). The box plot is written to a `figuras/` folder next to the script (`FIGDIR`,
line 26; in v1.0.0 it pointed to a folder of the first author's computer), which must exist. Copy
`data/Custos.csv` and `data/GWP.csv` into `code/python/`, copy
`results/estatistica_out/estatistica_resultados.csv` into `code/python/estatistica_out/` and create
`code/python/figuras/` first; then, from the repository root:
```bash
python code/python/testes_significancia.py
```
- Output: `estatistica_out/_estatistica_resumo.csv` (median and IQR per technique and K),
  `estatistica_out/_estatistica_friedman.csv`, `estatistica_out/_estatistica_pairwise.csv`,
  `tab_estatistica.tex` next to the script and the box-plot `figuras/fig11_estatistica_boxplot.png`.

### `code/python/analise_ablacao.py` — tests of the multi-child ablation (added in v2.0.0)
Joins `results/ablacao_out/ablacao_resultados.csv` and
`results/estatistica_out/estatistica_resultados.csv` (paired by seed) and computes, per K, the
hypervolume summaries, the Friedman test over the 13 configurations and the planned contrasts
(paired Wilcoxon tests with Holm correction), with the normalization of the first version
(`ERRATA.md`, item 5). It reads the data from `data/` and the results from `results/`, and writes to
a separate folder, by default `analise_ablacao_out` in the current folder:
```bash
python code/python/analise_ablacao.py --out <output folder>
```
- Output: `_ablacao_resumo.csv`, `_ablacao_friedman.csv`, `_ablacao_contrastes.csv`,
  `tab_ablacao.tex`, `fig12_ablacao_msweep.png` and `fig13_ablacao_enxertos.png` (Figures 21 and 22
  of the dissertation; the 12 and 13 in the file names are not the figure numbers). With the
  versions of `article/code/python/requirements.txt` (`code/python/requirements.txt` does not fix
  the versions of the analysis packages), the three CSV files are identical byte for byte to those
  of `results/ablacao_out/`, and the two PNG files to the figures of the dissertation.

### `code/python/mosmac_reo.py` — MO-SMAC (ParEGO variant)
Runs the multi-objective algorithm-configuration method as a direct optimizer (13 categorical
parameters × 500 levels). Requires the official `smac` package (see `code/python/requirements.txt`).
It reads `Custos.csv` and `GWP.csv` from the folder of the script (copy them from `data/`) and
writes there the SMAC3 output folder `smac3_out_<tag>/` and `Fronteira_Pareto_MOSMAC_<tag>.csv`.
This is the version that produced the 5,000-evaluation runs used by the dissertation and the article
(`results/Fronteira_Pareto_MOSMAC_base5000.csv`, `results/Fronteira_Pareto_MOSMAC_k5_5000.csv`,
`results/mosmac_5000/`); with `overwrite=False` it resumes an interrupted run from its SMAC3 output
folder. The fronts of v1.0.0 (`results/Fronteira_Pareto_MOSMAC_base.csv`, `_k5.csv`) come from runs
of 500 evaluations.
```bash
python code/python/mosmac_reo.py --n-trials 5000 --kmax inf --seed 42 --tag base5000
python code/python/mosmac_reo.py --n-trials 5000 --kmax 5 --seed 42 --tag k5_5000
```
The column `Tempo_Total_Segundos` of the output CSV measures only the last invocation of the script;
for resumed runs, use `article/code/python/smac_tempo.py` on the `runhistory.json` (`ERRATA.md`,
item 7).

## Metrics convention

Indicators are computed after normalizing both objectives by the range of an exact front; HV is
reported as a fraction of the HV of that front, with reference point (1.1, 1.1) in the normalized
space. In the first version, the front used for normalization is the unconstrained one for every K,
including K = 2 and K = 5; the article normalizes by the exact front of each K
(`article/exact/fronts/`).
