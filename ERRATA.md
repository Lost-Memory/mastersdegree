# Errata of the first version (v1.0.0)

The files of v1.0.0 are kept byte for byte (except those listed in `CHANGELOG.md`), including
their original labels. The items below state what is wrong in them or in their documentation, as
established in the article (Section IV-C, "Competing Algorithms and Parameters", and the paragraph
on the deterministic baselines) or, for item 10, by recomputation with the tolerance of the article,
and which files are affected. Configuration names of the
checkpoints are mapped to the labels of the article in `article/configurations.csv`.

1. **MOEA/D-AV is a standard MOEA/D.** The algorithm labeled MOEA/D with adaptive population
   grows or shrinks its population only while it has fewer than 500 individuals; with N = 500 the
   rule never fires. The same holds for MOEA/D-STN. The article reports it as MOEA/D; the runs keep
   the configuration name `MOEAD_AV`.
   Affected: `code/matlab/Master_Optimizer_REO_V5_MC.m` (`RunMOEAD_AV`, `RunMOEAD_STN`),
   `code/matlab/Estatistica_REO_V5.m` (`RunMOEAD_AV`), `code/python/testes_significancia.py`
   (label), `results/Fronteira_Pareto_Global*.xlsx`, `results/_metricas_v5.csv`,
   `results/estatistica_out/_estatistica_resumo.csv` and
   `results/estatistica_out/_estatistica_pairwise.csv` (label `MOEA/D-AV`),
   `results/estatistica_out/estatistica_resultados.csv` and
   `results/estatistica_out/ck_K*_MOEAD_AV.mat` (name `MOEAD_AV`),
   `figures/fig11_estatistica_boxplot.png`.

2. **The MOPSO of the first version has two defects.** (a) Its repository stopped accepting new
   solutions once full (`code/matlab/Estatistica_REO_V5.m`, line 270, truncates the number of
   entering members), so the grid-based pruning was never executed. (b) It ran 2,000 iterations
   (`code/matlab/Estatistica_REO_V5.m`, line 36), which with the turbulence operator amounts to about
   1.33 × 10⁶ expected evaluations instead of the 10⁶ of the other methods. The article uses a
   corrected MOPSO with 1,500 iterations (configuration `MOPSO_C`).
   Affected: the `MOPSO` runs of `results/estatistica_out/` (`est:MOPSO`), the MOPSO rows of
   `results/_metricas_v5.csv` and of the single-run workbooks, and the multi-child MOPSO of the
   dissertation's ablation, `results/ablacao_out/ck_K*_MC_MOPSO.mat` (`abl:MC_MOPSO`), which is
   built on the same MOPSO. None of these runs is used in the article.

3. **"Branch and Bound" and "Relax. Lagrangiana" duplicate the decomposition.** In the unconstrained
   case both were the same per-input minimization, with no branching and a zero multiplier; they
   returned the same 24 points as the weighted-sum MILP except for the tie at w = 0. The article
   reports the decomposition once.
   Affected: `code/matlab/Master_Optimizer_REO_V5_MC.m` (`RunBNB`, `RunLagrangiana`),
   `results/Fronteira_Pareto_Global.xlsx`, `results/_metricas_v5.csv`.

4. **"Lexicografico" is not an exact method.** It is a stochastic two-phase local search, run once
   and without a fixed seed: from 500 random vectors, 1,000 iterations of single-component moves
   that are kept if the cost decreases, then 1,000 iterations that lower the GWP within 1.05 times
   the best cost of the first phase. The article reports it as "lexicographic local search", for
   K = 13 only.
   Affected: `code/matlab/Master_Optimizer_REO_V5_MC.m` (`RunLexicografico`),
   `results/Fronteira_Pareto_Global.xlsx`, `results/_metricas_v5.csv`.

5. **The indicators for K < 13 of the first version were normalized by the unconstrained front.**
   The hypervolume and IGD for K = 2 and K = 5 were computed after normalizing by the range of the
   exact front of the unconstrained problem (K = 13), not by the exact front of each K. The article
   normalizes by the exact front of each K. For example, the median HV ratio of MO-MC-SHADE in the
   30-run study is 0.9311 (K = 2) and 0.9836 (K = 5) under the first normalization and 0.9992 and
   0.9921 under the normalization of the article.
   Affected: `code/python/analise_k5_run1.py` (docstring, line 4), `results/_metricas_k5_run1.csv`,
   `code/python/testes_significancia.py` (the exact front used for normalization is the
   unconstrained one for every K), `results/estatistica_out/_estatistica_resumo.csv`,
   `results/estatistica_out/_estatistica_friedman.csv` and
   `results/estatistica_out/_estatistica_pairwise.csv`, the table of medians in the v1.0.0 README,
   and the "Metrics convention" section of the v1.0.0 `code/README.md`; likewise the analysis of the
   multi-child ablation of the dissertation added in v2.0.0 (`code/python/analise_ablacao.py`,
   `results/ablacao_out/_ablacao_resumo.csv`, `results/ablacao_out/_ablacao_friedman.csv` and
   `results/ablacao_out/_ablacao_contrastes.csv`).

6. **"MO-MC-SHADE is significantly better than every other technique" holds only within the five
   techniques of the first version** (MO-MC-SHADE, MO-MCDE, NSGA-II, the standard MOEA/D and the
   defective MOPSO), under the normalization of item 5. In the comparison of the article, which
   adds six algorithms, one of two adaptive DE methods, MO-SHADE or MOSaDE, is numerically best in
   every setting, and MO-MC-SHADE is significantly worse than the best-ranked method on HV and
   IGD⁺.
   Affected: the v1.0.0 README ("Results in this release"), `results/estatistica_out/_estatistica_pairwise.csv`.

7. **The MO-SMAC-PE results published in v1.0.0 come from runs of 500 evaluations**
   (`results/Fronteira_Pareto_MOSMAC_base.csv`, `results/Fronteira_Pareto_MOSMAC_k5.csv`, and the
   MO-SMAC-PE rows of `results/_metricas_v5.csv` and `results/_metricas_k5_run1.csv`). The
   dissertation and the article use runs of 5,000 evaluations, added in v2.0.0
   (`results/Fronteira_Pareto_MOSMAC_base5000.csv`, `results/Fronteira_Pareto_MOSMAC_k5_5000.csv`).
   In these two files the column `Tempo_Total_Segundos` is not a valid running time: it holds the
   duration of the last resumed invocation of the script (0.50 s and 32,942.03 s). The wall-clock
   times reported in the article (74,251 s and 74,164 s, with 0.44 s and 3.56 s spent in the
   objective evaluations) are derived from `results/mosmac_5000/*/runhistory.json` by
   `article/code/python/smac_tempo.py`.

8. **The Zenodo record of v1.0.0** (DOI 10.5281/zenodo.21481074, version label "Master-Degree")
   archives commit `9586483` of 2026-07-21, not the tag `v1.0.0` (`0e286f6`). That earlier state
   does not contain `results/estatistica_out/`, `code/python/testes_significancia.py` or
   `figures/fig11_estatistica_boxplot.png`; the statistical validation is archived on Zenodo only
   from v2.0.0 on. The tag `Master-Degree`, referenced by that record
   (`https://github.com/Lost-Memory/mastersdegree/tree/Master-Degree`), was later moved to `0e286f6`,
   so the GitHub link of the record no longer shows the archived state.

9. **Single-run heuristics not repeated.** The single-run results of MOGA, SI-CDC, MOEA/D-PS and
   MOEA/D-STN (`results/Fronteira_Pareto_Global.xlsx`, `results/_metricas_v5.csv`) are not
   repeated in the article, whose comparison rests on repeated runs.

10. **The purity of MO-MC-SHADE in `results/_metricas_v5.csv` is 2.92% (9 of 308 points)** because
    `code/python/analise_v5.py` (lines 109 and 132) matches the points with the exact front after
    rounding the cost to 0.01 and the GWP to 0.0001. With the tolerance of the article (10⁻⁹ in the
    normalized space), 7 of the 308 points lie on the exact front (2.27%). The other purities of the
    file are unaffected.
    Affected: `code/python/analise_v5.py`, `results/_metricas_v5.csv`.

## Other corrections to the v1.0.0 documentation

- The v1.0.0 README stated that runs for K ∈ {2, 3, 5, 8, 10, 13} are provided. The single-run
  results cover the unconstrained regime and K = 5 (`results/Fronteira_Pareto_Global_K5.xlsx`, with
  the MILP, MO-MCDE and MO-MC-SHADE), and the 30-run study covers K ∈ {2, 5, 13}.
- `data/DATA_DICTIONARY.md` was corrected in v2.0.0 (units per kg of REO, the region CN-NM is
  Inner Mongolia, column names of the 13 × 4 files; the anchors reproduce the costs of the 13 × 4
  inventory exactly and its GWP rounded to 10⁻⁹, the resolution of `data/GWP.csv`; ten cost and ten
  GWP outliers per input, five low and five high, at about 2.4 to 3.6 standard deviations, except
  that the two degenerate inputs receive outliers only in their nonzero objective, so that there are
  120 cost and 120 GWP outliers in total).
- `code/python/requirements.txt` of v1.0.0 did not list SciPy, which
  `code/python/testes_significancia.py` imports; it was added in v2.0.0.
