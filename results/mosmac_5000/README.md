# SMAC3 run histories of the 5,000-evaluation MO-SMAC-PE runs

Paths are given from the root of the repository. `results/mosmac_5000/base5000/` (unconstrained,
K = 13) and `results/mosmac_5000/k5_5000/` (K = 5) hold the `runhistory.json` and
`optimization.json` written by SMAC3 2.4.0 for the runs of `code/python/mosmac_reo.py` with
`--n-trials 5000 --seed 42` (tags `base5000` and `k5_5000`). Their nondominated sets are
`results/Fronteira_Pareto_MOSMAC_base5000.csv` and `results/Fronteira_Pareto_MOSMAC_k5_5000.csv`.
The `scenario.json` files of the runs are not included.

The runs were interrupted and resumed. `article/code/python/smac_tempo.py` derives from the two
`runhistory.json` files the wall-clock times reported in the article (sum of the intervals between
consecutive evaluations up to 300 s: 74,251.2 s and 74,163.6 s) and the total time of the objective
evaluations (0.442 s and 3.562 s); the command is given in `article/README.md`, Section 7.
The cumulative time recorded by SMAC in `optimization.json` (`used_walltime`: 74,343 s and
80,024 s) is 92 s and 5,860 s longer than these wall-clock times: it counts some time outside the
intervals between recorded evaluations, but not the whole pauses between sessions (133,647 s and
11,140 s).
