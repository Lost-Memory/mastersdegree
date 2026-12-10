# Multi-child ablation of the dissertation (first version)

Files of `results/ablacao_out/` (added in v2.0.0): 30 runs (seeds 1 to 30) of eight configurations
for each K ∈ {2, 5, 13}, and the analysis of the dissertation. Paths are given from the root of the
repository; a file name without a folder is a file of `results/ablacao_out/`, except the outputs
that `code/python/analise_ablacao.py` writes to its own output folder.

- Produced by `code/matlab/Ablacao_REO_V6.m`:
  - `ck_K<K>_<configuration>.mat`: one checkpoint per configuration and K (fields `K`, `NSEEDS`,
    `tech`, `par`, `fronts`, `tempos`, `nds`; see `article/README.md`, Section 4). Configurations:
    `GDE3`, `MO_MCSHADE_M1`, `MO_MCSHADE_M2`, `MO_MCSHADE_M8`, `MO_MCDE_M1`, `MC_NSGA2`,
    `MC_NSGA2_M1` and `MC_MOPSO`.
  - `ablacao_resultados.csv` (one row per point of every run) and `ablacao_log.txt`.
- Produced by `code/python/analise_ablacao.py` from `ablacao_resultados.csv` and
  `results/estatistica_out/estatistica_resultados.csv`: `_ablacao_resumo.csv`,
  `_ablacao_friedman.csv` and `_ablacao_contrastes.csv` (hypervolume summaries, Friedman test and
  planned contrasts of the dissertation). The script writes them to its output folder (`--out`),
  together with the table `tab_ablacao.tex` and Figures 21 and 22 of the dissertation (files
  `fig12_ablacao_msweep.png` and `fig13_ablacao_enxertos.png`, which are not stored here). With the
  versions of `article/code/python/requirements.txt`, the three CSV files come out identical byte
  for byte to these files, and the two figures to those of the dissertation (the table of the
  dissertation has the same values, with decimal commas).

The article reuses the runs of all configurations except `MC_MOPSO`, which is built on the MOPSO of
the first version and inherits its defects (`ERRATA.md`, item 2). The indicators of the dissertation
in these CSV files follow the normalization of the first version (`ERRATA.md`, item 5); the
indicators of the article are in `article/results/metrics/metricas_todas.csv`.

In line 34 of `ablacao_log.txt`, the local path prefix of the output folder was replaced by
`<local>`; nothing else was changed.
