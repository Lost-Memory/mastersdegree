# MATLAB code of the article

Paths are given from the root of the repository; a file or folder name without a path (such as
`rodar_r1.m`, `Revisao_R1.m` or `out_comp`) is in `article/code/matlab/`, except the file names
given as contents of an output folder. Requires MATLAB (the runs used R2021a) with the
Parallel Computing and Statistics toolboxes. Copy `data/Custos.csv` and `data/GWP.csv` into
`article/code/matlab/` (as in the first version) and run everything from that folder, for example
`cd article/code/matlab` and then `matlab -batch rodar_r1`. The `rodar_*.m` scripts change to their
own folder; `Revisao_R1.m`, `Revisao_R1x.m`, `Tempo_R1.m` and `Tempo_R1b.m` read `Custos.csv` and
`GWP.csv` from the current folder and write their outputs to `out_*` folders in it. Checkpoints that
already exist are skipped, so an interrupted queue can be restarted.

| Script | What it runs | Output folder | In the package |
|---|---|---|---|
| `rodar_r1.m` | `Revisao_R1.m`: a single-seed check of two M = 1 cells (seed 1, K = 13), then groups `comp`, `fat`, `rep`, `enc` | `out_valid_m1`, `out_comp`, `out_fat`, `out_rep`, `out_enc` | `article/runs/comp`, `article/runs/fat`, `article/runs/rep`, `article/runs/enc` (the check is not included) |
| `rodar_r1b.m` | `Revisao_R1.m`, group `valid`: repetition of the four configurations of `est` used by the article | `out_diag` | `article/runs/diag` |
| `rodar_r1x.m` | `Revisao_R1x.m`: groups `extra`, `fat` (the two M = 1 cells of `abl`, with diagnostics), `congelada`, `repx` | `out_extra`, `out_fatdiag`, `out_congelada`, `out_repx` | `article/runs/extra`, `article/runs/fatdiag`, `article/runs/cong`, `article/runs/repx` |
| `rodar_tempo.m` | `Revisao_R1x.m`, group `tempo` (complete runs, seeds 1 to 5, K = 13, 5, 2) | `out_tempo` | `article/runs/timing/complete_runs/session1` |
| `rodar_tempo_b.m` | the same for K = 13, 5 (second session) | `out_tempo_b` | `article/runs/timing/complete_runs/session2` |
| `Tempo_R1.m` | cost of one evaluation (part A) and master–slave MO-MC-SHADE (part C) | `out_tempo` | `article/runs/timing/evaluation_and_parallel/session1` |
| `Tempo_R1b.m` | the same, second session | `out_tempo_b` | `article/runs/timing/evaluation_and_parallel/session2` |

Run them in the order of the table (`matlab -batch rodar_r1`, `matlab -batch rodar_r1b`, and so
on; `Tempo_R1` and `Tempo_R1b` are run the same way). The timing scripts must run with no other load
on the machine. In the original runs, the complete-run timing and `Tempo_R1.m`/`Tempo_R1b.m` were run
from two different folders; here both write to `out_tempo` and `out_tempo_b`, with different file
names (`ck_*.mat` and `log.txt`; `tempo_avaliacao.csv`, `tempo_paralelo.csv` and `log_tempo.txt`).

**Environment variables.** `Revisao_R1.m` and `Revisao_R1x.m` read:

| Variable | Meaning | Format |
|---|---|---|
| `R1_GROUP` | group of configurations: `valid`, `comp`, `fat`, `enc`, `rep`; in `Revisao_R1x.m` also `extra`, `congelada`, `repx`, `tempo` (default `valid`) | name |
| `R1_OUT` | output folder, created in the current folder (default `out_<group>`) | name |
| `R1_KLIST` | values of K | comma-separated list, for example `13,5,2` |
| `R1_SEEDS` | seeds (default 1 to `R1_NSEEDS`) | comma-separated list |
| `R1_NSEEDS` | number of seeds when `R1_SEEDS` is empty (default 30) | number |
| `R1_TECHS` | subset of the configurations of the group (default: all) | comma-separated list of configuration names |
| `R1_WORKERS` | size of the parallel pool | number |
| `R1_INSTR` | evaluation counters (`Revisao_R1x.m` only; on by default, always off in the group `tempo`) | number; `0` switches them off |

The `rodar_*.m` queues set these variables. `R1_WORKERS` only sets the size of the pool: every run
restarts the generator with `rng(s, 'twister')`, so the results do not depend on it, and runs with
1 worker reproduce bit for bit those made with 11. The queues set it to the smaller of 11 and
`feature('numcores')` (number of physical cores); the group `tempo` uses 5 workers by design, and
part C of `Tempo_R1.m` and `Tempo_R1b.m` opens pools of up to 12 workers. If a group fails, the queue
goes on with the next one and ends with an error that lists the failed groups, so that
`matlab -batch` returns a nonzero exit code. `R1_SCALE` and `T_SMOKE` are for smoke tests only and
must stay unset in the experiments.

Without `R1_TECHS`, the group `comp` runs eight configurations, including `NSGA2` and `MOEAD_AV`,
which are not in `article/runs/comp` (`rodar_r1.m` selects the other six). A subset is run by setting
the variables by hand; for example, from `article/code/matlab/`, in MATLAB:

```matlab
setenv('R1_GROUP','comp'); setenv('R1_OUT','out_check'); setenv('R1_KLIST','13'); setenv('R1_SEEDS','1'); setenv('R1_TECHS','MOSHADE'); setenv('R1_WORKERS','1'); Revisao_R1
```

takes about 20 s and writes `out_check/ck_K13_MOSHADE.mat`, whose run is identical (fields `fronts`,
`genos`, `fenos`, `diags`, `snaps`, `traces` and `nfe`) to seed 1 of
`article/runs/comp/ck_K13_MOSHADE.mat`.
