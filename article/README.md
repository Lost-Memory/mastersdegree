# Material of the article

M. Crepaldi da Silva, G. A. Lovón Canchumani, and R. C. Thom de Souza, "Multi-Child Differential
Evolution for Low-Carbon Rare Earth Supplier Selection: An Exact-Front Benchmark and Ablation
Study," *IEEE Access* (under review).

All paths in this file are given from the root of the repository (for example
`article/results/tables/tab_exact.tex`, `article/code/python/metricas_r1.py`,
`code/python/analise_v5.py`, `results/estatistica_out/` or `data/Custos.csv`). Commands state the
folder they are run from.

## 1. What the article does

The article computes the exact Pareto fronts of the bi-objective (cost versus GWP) supplier
selection problem of `data/`: the unconstrained front by iterated Pareto sums and the fronts under
a limit of K distinct suppliers, for every K, by dynamic programming over partitions of the inputs.
Against these fronts it compares eleven multi-objective algorithms, including multi-objective
versions of multi-child differential evolution (MO-MCDE and MO-MC-SHADE), over 30 paired runs for
K ∈ {2, 5, 13}, together with deterministic baselines. A factorial ablation with control cells and
experiments on the number of children, the order of the supplier labels, the repair operator and the
running time separate the components that drive the results.

## 2. Tables and figures

All result files are in `article/results/`. `article/code/python/reproduzir.sh` runs the Python
scripts below in order (step numbers below).

| Article | Label | File | Produced by |
|---|---|---|---|
| Fig. 1 | `fig:graphical` | `article/results/figures/graphical_abstract_r1.html` | HTML page from which the PNG of Fig. 1 was rendered |
| Table 1 | `tab:params` | — | written by hand (settings of `article/code/matlab/Revisao_R1.m` and `article/code/matlab/Revisao_R1x.m`) |
| Table 2 | `tab:exact` | `article/results/tables/tab_exact.tex` | `article/code/python/tabelas_r1.py` (step 7), from `article/exact/fronts/` |
| Fig. 2 | `fig:exact` | `article/results/figures/fig_exact_fronts.png` | `article/code/python/figuras_r1.py` (step 8) |
| Fig. 3 | `fig:front` | `article/results/figures/fig_front.png` | `article/code/python/figuras_r1.py` (step 8), from the checkpoints of `est` and `comp` |
| Fig. 4 | `fig:consolidation` | `article/results/figures/fig_consolidation.png`; `article/results/consolidation/consolidacao.csv` | `article/code/python/consolidacao_r1.py` (step 5), `article/code/python/figuras_r1.py` (step 8) |
| Table 3 | `tab:deterministic` | `article/results/tables/tab_deterministic.tex`; `article/results/deterministic/` | `article/code/python/deterministicos_r1.py` (step 4), `article/code/python/tabelas_r1.py` (step 7) |
| Table 4 | `tab:comparison` | `article/results/tables/tab_comparison.tex`; `article/results/statistics/principal_*` | `article/code/python/estatistica_r1.py` (step 2), `article/code/python/tabelas_r1.py` |
| Fig. 5 | `fig:cd` | `article/results/figures/fig_cd.png` | `article/code/python/figuras_r1.py`, from `article/results/statistics/` |
| Table 5 | `tab:settings` | `article/results/tables/settings.tex`; `article/results/statistics/parametros_*` | `article/code/python/estatistica_r1.py`, `article/code/python/tabelas_r1.py` |
| Table 6 | `tab:factorial` | `article/results/tables/tab_factorial.tex`; `article/results/factorial/`, `article/results/statistics/fatorial_*` | `article/code/python/fatorial_r1.py` (step 3), `article/code/python/estatistica_r1.py`, `article/code/python/tabelas_r1.py` |
| Table 7 | `tab:controls` | `article/results/tables/controls.tex`; `article/results/statistics/controle_*` | `article/code/python/estatistica_r1.py`, `article/code/python/tabelas_r1.py` |
| Table 8 | `tab:multichild` | `article/results/tables/multichild.tex`; `article/results/statistics/multifilho_*` | `article/code/python/estatistica_r1.py`, `article/code/python/tabelas_r1.py` |
| Fig. 6 | `fig:msweep` | `article/results/figures/fig_msweep.png` | `article/code/python/figuras_r1.py` |
| Table 9 | `tab:encoding` | `article/results/tables/encoding.tex`; `article/results/statistics/codificacao_*` | `article/code/python/estatistica_r1.py`, `article/code/python/tabelas_r1.py` |
| Table 10 | `tab:repair` | `article/results/tables/repair.tex`; `article/results/statistics/reparo_*` | `article/code/python/estatistica_r1.py`, `article/code/python/tabelas_r1.py` |
| Fig. 7 | `fig:speedup` | `article/results/figures/fig_speedup.png`; `article/results/timing/tempo_paralelo_*.csv` | `article/code/python/tempo_r1.py` (step 6), `article/code/python/figuras_r1.py` |
| Table 11 | `tab:timing` | `article/results/tables/tab_timing.tex` (= `article/results/timing/tab_timing.tex`) | `article/code/python/montar_tempo_final.py`, `article/code/python/tempo_r1.py` (step 6) |
| Tables 12–14 | `tab:full-hv`, `tab:full-igdp`, `tab:full-igd` | `article/results/tables/full-hv.tex`, `article/results/tables/full-igdp.tex`, `article/results/tables/full-igd.tex` | `article/code/python/estatistica_r1.py`, `article/code/python/tabelas_r1.py` |
| Table 15 | `tab:descriptive` | `article/results/tables/tab_descriptive.tex` | `article/code/python/tabelas_r1.py`, from `article/results/metrics/metricas_todas.csv` |

Numbers quoted in the text come from the same files and from:
`article/results/metrics/metricas_todas.csv` (indicators of each of the 4,200 runs of the quality
experiments, at full precision: HV ratio, IGD, IGD⁺, GD, purity, coverage, time, evaluations),
`article/results/statistics/resumo_testes.csv` (Friedman, Nemenyi and Wilcoxon summaries of every
family, K and indicator), `article/results/diagnostics/` (repair activity, bound corrections and
label concentration per run, step 9, with `article/code/python/faixas_reparo.py` for the ranges
quoted in the text), `article/results/regions/` (coverage of the cost end, middle and GWP end of the
exact front, step 10), `article/results/deterministic/suportados_K*.csv` (supported points of each
exact front) and `article/results/timing/log.txt`. The statistics files are named
`<family>_K<K>_<indicator>.csv`, where the families are `principal` (the eleven algorithms),
`fatorial`, `controle`, `multifilho` (multi-child), `parametros` (settings), `codificacao`
(encoding) and `reparo` (repair), and the indicators are `HV`, `IGDp` (IGD⁺) and `IGD`;
`*_contrastes.csv` holds the planned contrasts. `article/results/figures/` also contains three
figures that are not in the article (`article/results/figures/fig_boxplot.png`,
`article/results/figures/fig_boxplot_igdp.png`, `article/results/figures/fig_cd_igdp.png`).

## 3. Experiments and runs

`article/configurations.csv` lists every configuration, one row per source and configuration, with
the columns `source`, `config` (configuration name in the checkpoints), `article_label` (label in
the article; for the twelve cells of the factorial design, the terms of Table 6: mutation,
control of F and Cr, bound correction), `description`, `role`, `repeats` (for the repetitions
`diag` and `fatdiag`, the configuration of `est` or `abl` that is repeated), `test_families`
(families of statistical tests in which the configuration takes part), `K`, `runs_per_K` and
`runs`.

Every configuration of the quality experiments (all sources except the timing runs) was run with
seeds 1 to 30 for each of its values of K, with a population of 500. The budget is 10⁶ evaluations
after the initial population (1,000,500 evaluations in total, column `nfe` of
`article/results/metrics/metricas_todas.csv`) for every configuration except the MOPSO variants:
the corrected MOPSO (`MOPSO_C`), MC-MOPSO (`MC_MOPSO_C`) and MOPSO with original settings
(`MOPSO_STD`) are set to about 10⁶ evaluations, and their count varies slightly with the turbulence
operator (999,669 to 1,001,746 in total); the defective MOPSO of the first version (`est:MOPSO`),
which the article does not use, ran about 1.33 × 10⁶ expected evaluations (`ERRATA.md`, item 2),
and the MC-MOPSO of the first version (`abl:MC_MOPSO`), built on it and also not used, inherits its
defects. The runs of the first version (`est`, `abl`) did not record the number of evaluations.
Runs with the same seed are paired. The timing runs use seeds 1 to 5 (Section 6). MO-SMAC-PE and
the lexicographic local search of the first version are single runs (Section 7 and `ERRATA.md`).

| Source | Folder | Configurations | K | Runs | Content |
|---|---|---|---|---|---|
| `est` | `results/estatistica_out/` | 5 | 2, 5, 13 | 450 | 30-run study of the first version: MO-MC-SHADE, MO-MCDE, NSGA-II, MOEA/D (`MOEAD_AV`), and the defective MOPSO, which the article does not use |
| `abl` | `results/ablacao_out/` | 8 | 2, 5, 13 | 720 | multi-child ablation of the first version: GDE3, MO-MC-SHADE with M = 1, 2, 8, MO-MCDE with M = 1, MC-NSGA-II with M = 1 and 4, and MC-MOPSO, which the article does not use |
| `comp` | `article/runs/comp/` | 6 | 2, 5, 13 | 540 | comparison: SPEA2, SMS-EMOA, MOEA/D-DE, MOSaDE, MO-SHADE, MOPSO |
| `fat` | `article/runs/fat/` | 10 | 2, 5, 13 | 900 | factorial cells (the other two cells are `abl:MO_MCSHADE_M1` and `abl:MO_MCDE_M1`) |
| `rep` | `article/runs/rep/` | 8 | 2, 5 | 480 | repair variants RW, RG, RR and Lamarckian R0 for MO-MC-SHADE and NSGA-II |
| `enc` | `article/runs/enc/` | 6 | 5, 13 | 360 | permuted and cost-sorted labels for MO-MC-SHADE, MO-MCDE and NSGA-II |
| `extra` | `article/runs/extra/` | 4 | 2, 5, 13 | 360 | MC-MOPSO on the corrected MOPSO; NSGA-II, MOEA/D and MOPSO with the settings of their original papers |
| `cong` | `article/runs/cong/` | 3 | 2, 5, 13 | 270 | control cells: frozen memory (c = 0) and fixed F = Cr = 0.5 |
| `repx` | `article/runs/repx/` | 2 | 2, 5 | 120 | repair RW for MO-SHADE and MOSaDE |
| | | | | **4,200** | runs with indicators (`article/results/metrics/metricas_todas.csv`) |
| `diag` | `article/runs/diag/` | 4 | 2, 5, 13 | 360 | repetition of the four `est` configurations used by the article, with diagnostics |
| `fatdiag` | `article/runs/fatdiag/` | 2 | 2, 5, 13 | 180 | repetition of `abl:MO_MCSHADE_M1` and `abl:MO_MCDE_M1`, with diagnostics |
| `timing_session1` | `article/runs/timing/complete_runs/session1/` | 11 | 2, 5, 13 | 165 | timing of complete runs, seeds 1 to 5 |
| `timing_session2` | `article/runs/timing/complete_runs/session2/` | 11 | 5, 13 | 110 | timing of complete runs, seeds 1 to 5 |

In total, 4,200 runs with indicators, 540 diagnostic runs and 275 timing runs of complete runs
(5,015), besides the 60 master–slave timing runs of Section 6, which record their times and memory
use but not their approximations.

The eleven algorithms of the comparison are MO-MC-SHADE, MO-MCDE, NSGA-II and MOEA/D (`est`), GDE3
(`abl`), and SPEA2, SMS-EMOA, MOEA/D-DE, MOSaDE, MO-SHADE and MOPSO (`comp`). The sources `est` and
`abl` are runs of the first version of the study, reused by the article. The repeated runs `diag`
and `fatdiag` were made with the harness of the article and the evaluation counters switched on.
They repeat `diag:FAT_ctpb_shade_mid_M4` → `est:MO_MCSHADE`, `diag:FAT_rand1_dither_clip_M4` →
`est:MO_MCDE`, `diag:MOEAD_AV` → `est:MOEAD_AV`, `diag:NSGA2` → `est:NSGA2`,
`fatdiag:FAT_ctpb_shade_mid_M1` → `abl:MO_MCSHADE_M1` and `fatdiag:FAT_rand1_dither_clip_M1` →
`abl:MO_MCDE_M1` (column `repeats` of `article/configurations.csv`), and they return the same
objective vectors, in the same order, as the runs they repeat, for 360 of 360 runs of `est` and 180
of 180 runs of `abl` (checked by `article/code/python/comparar_valid.py` and
`article/code/python/comparar_fatdiag.py`). The indicators of the article use `est` and `abl`; the
diagnostics of these configurations come from `diag` and `fatdiag`.
`article/results/metrics/metricas_todas.csv` also contains 180 rows of the first version that belong
to no test family (`est:MOPSO`, `abl:MC_MOPSO`).

GDE3 is the factorial cell (rand/1, fixed F = 0.5 and Cr = 0.9, clipping) with the settings of
Table 1. In the comparison it is represented by `abl:GDE3`; the factorial uses the cell
`fat:FAT_rand1_fixed_clip_M1`, which was run anew and is equivalent to it, but not identical run by
run, since the two differ in the random-number stream. The timing runs use this factorial cell for
GDE3.

## 4. File formats

**Checkpoints of the article** (`article/runs/*/ck_K<K>_<configuration>.mat`, MATLAB v7, readable
with `scipy.io.loadmat`). One file per configuration and K; cell arrays have one entry per seed.

| Field | Content |
|---|---|
| `K`, `name`, `runner`, `par`, `enc`, `repair`, `seeds` | K, configuration name, algorithm, parameter struct, label encoding (`orig`, `perm`, `sort`), repair operator (`R0`, `RW`, `RG`, `RR`), seeds |
| `fronts` | approximation returned by each run: cost and GWP of each point (double) |
| `genos` | the corresponding decision vectors of the algorithm, rounded (int16); the evaluation clips them to [1, 500], maps them to supplier labels in the encoding variants, and repairs them when K < 13 |
| `fenos` | the evaluated supplier assignment of each point (int16, 1-based supplier labels of `data/Custos.csv`) |
| `tempos`, `nfe` | wall-clock time (s) and number of evaluations of each run |
| `diags` | evaluation counters: evaluations, repaired evaluations, changed components, components on the bounds, histograms of the labels before and after repair and of the labels introduced by the repair |
| `snaps` | approximations at fixed numbers of evaluations and generations |
| `traces` | per-generation traces (for example successes and parameter-memory means of the DE variants) |

In the runs of MOPSO (`MOPSO_C`), MC-MOPSO (`MC_MOPSO_C`), MOPSO with original settings
(`MOPSO_STD`) and MOEA/D (`MOEAD_AV`), `fenos` is zero: these runners do not return the repaired
assignment. For them, `article/runs/approximations/` recomputes the assignment from `genos` (see
below). The counters in `diags` are recorded only when the instrumentation is on; they are not
recorded in the timing runs.

**Checkpoints of the first version** (`results/estatistica_out/ck_*.mat`,
`results/ablacao_out/ck_*.mat`): fields `K`, `NSEEDS`, `tech`, `par`, `fronts`, `tempos` and `nds`
(number of points). They hold no seeds, decision vectors or assignments; the runs are seeds 1 to 30
in cell order (`rng(s, 'twister')` in `code/matlab/Estatistica_REO_V5.m` and
`code/matlab/Ablacao_REO_V6.m`).

**Approximations** (`article/runs/approximations/<source>.csv.gz`, produced by
`article/code/python/exportar_aproximacoes.py`): one row per point of the set returned by each run
of the sources below, with columns `config`, `K`, `seed`, `point` (1-based position in `fronts`),
`cost`, `gwp` (shortest representation that reproduces the stored double), `n_suppliers`,
`x1` … `x13` and `assignment`.
`x<i>` is the supplier of input i (inputs in the row order of `data/Custos.csv`), given as its
1-based label j, that is, the column "Fornecedor j" (the (j+1)-th column, for example
"Fornecedor 001 (CN-NM)" for j = 1) of `data/Custos.csv` and `data/GWP.csv`. `assignment` is
`stored` (taken from `fenos`, whose objectives are checked against `fronts`), `recomputed_R0`
(recomputed from `genos` by clipping to [1, 500] and the repair R0 when K < 13, and checked against
`fronts` with relative tolerance 10⁻¹² and at most K distinct suppliers) or `unavailable` (runs of
the first version; `n_suppliers` and `x1` … `x13` empty).

| Source | Runs | Points | stored | recomputed_R0 | unavailable |
|---|---|---|---|---|---|
| est | 450 | 98,939 | 0 | 0 | 450 |
| abl | 720 | 160,580 | 0 | 0 | 720 |
| comp | 540 | 145,005 | 450 | 90 | 0 |
| fat | 900 | 81,055 | 900 | 0 | 0 |
| rep | 480 | 107,335 | 480 | 0 | 0 |
| enc | 360 | 95,611 | 360 | 0 | 0 |
| extra | 360 | 67,798 | 180 | 180 | 0 |
| cong | 270 | 59,179 | 270 | 0 | 0 |
| repx | 120 | 13,544 | 120 | 0 | 0 |
| diag | 360 | 74,840 | 270 | 90 | 0 |
| fatdiag | 180 | 22,969 | 180 | 0 | 0 |
| timing_session1 | 165 | 36,961 | 135 | 30 | 0 |
| timing_session2 | 110 | 28,240 | 90 | 20 | 0 |

The counts in the last three columns are runs. Every recomputed assignment reproduced the stored
objectives, and no stored assignment disagreed with them. The rows are the set returned by the
method; in 1,149 of the 5,015 runs it contains repeated objective vectors. None of the returned
points is dominated, and the indicators of `article/results/metrics/metricas_todas.csv`, including
`N`, use the distinct points of each run.

**CSV results.** `article/results/metrics/metricas_todas.csv` is the output of
`article/code/python/metricas_r1.py` (step 1 of `article/code/python/reproduzir.sh`), with the
values written at full precision (Python `repr` of each double) and Windows line endings. Columns:
`fonte` (source), `config`, `K`, `seed`, `tempo_s` (wall-clock time), `nfe` (evaluations; `nan` for
the first version, which did not record them), `N` (distinct nondominated points), `HV` (ratio to
the HV of the exact front), `IGD`, `IGDp` (IGD⁺), `GD`, `pureza` (purity) and `cobertura`
(coverage), with both objectives normalized by the range of the exact front of the same K.
`article/results/metrics/frentes_exatas_resumo.json` summarizes the exact fronts used. Column names
of the other CSV files are in Portuguese and follow the same conventions.

## 5. Exact fronts

`article/exact/fronts/frente_exata_K<K>.csv`, K = 1, …, 13: columns `custo` (cost), `gwp`,
`n_fornecedores` (number of distinct suppliers of the stored assignment) and `x1` … `x13` (1-based
supplier label of each input, inputs in the row order of `data/Custos.csv`, as in Section 4). Cost
and GWP are written exactly at the resolution of the data (10⁻⁶ and 10⁻⁹). The rows are sorted by
strictly increasing cost and strictly decreasing GWP: the first row is the lexicographic minimum of
cost (minimum cost, then minimum GWP) and the last row that of GWP. The files have Windows line
endings (CRLF), as written by Python's `csv` module. Every point is a supplier assignment whose
objectives and number of distinct suppliers were recomputed from the data. The stored assignment
does not in general use the fewest suppliers that attain its point; in these fronts,
`n_fornecedores` equals K for K ≤ 12, and for K = 13 it is 12 (150 points) or 13 (1,768 points).

| K | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 | 13 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Points | 9 | 62 | 182 | 254 | 303 | 494 | 697 | 781 | 814 | 918 | 1,159 | 1,431 | 1,918 |

The fronts were computed by `article/code/exact/exato_dp.py` in a single run for K = 1, …, 13 in
1,884 s (31.4 min) on one thread (`article/exact/fronts/log_dp.txt`,
`article/exact/fronts/resumo_dp.json`). Verification (`article/exact/verification/`):

- `article/exact/verification/conferencia.txt` (output of `article/code/exact/conferir_dp.py`;
  despite its original name it is not a JSON file): the fronts for K = 2, 3, 4 equal, point by point
  in integer arithmetic, those of the enumeration of supplier subsets
  (`article/exact/verification/enumeration/`, produced by `article/code/exact/exato_k2_enum.py` and
  `article/code/exact/exato_enum_k.py`, 62, 182 and 254 points in 17 s, 63 s and 2,020 s); the front
  for K = 13 equals the unconstrained front obtained by Pareto sums
  (`article/exact/verification/pareto_sum_K13.csv`, cost and GWP only, regenerated by
  `frente_irrestrita()` in `article/code/python/metricas_r1.py` or by `code/python/analise_v5.py`);
  the two extreme points of every front for K = 2, …, 13 coincide with the lexicographic minima of
  cost and of GWP obtained by MILP (`article/exact/verification/extremos_K_v3.csv`, produced by
  `article/code/exact/extremos_K.py`, which uses the model of `article/code/exact/exato_eps2.py`;
  log in `article/exact/verification/log_extremos_v3.txt`); and every point of the auxiliary point
  sets in `article/exact/verification/guide/` (55, 273 and 1,918 points for K = 2, 5, 13) is weakly
  dominated by the front. The report ends with `TUDO CONFERE` ("all checks pass").
- `article/exact/verification/brute_force/`: logs and summaries of
  `article/code/exact/teste_dp/forca_bruta.py`, which compares the dynamic program with exhaustive
  enumeration and with independent subset methods: 320, 120 and 16 small synthetic instances with
  many ties (seeds 2026, 77 and 99; 1,443, 536 and 73 comparisons by K) and seven reduced versions of
  the benchmark formed by subsets of its inputs and suppliers, all with no difference.
  `article/exact/verification/brute_force/rev_nforn_minimo.log`
  (`article/code/exact/teste_dp/rev_nforn_minimo.py`) shows that, on 40 small instances with ties,
  6 of 496 points carry more suppliers than the minimum that attains them, which is why
  `n_fornecedores` is not claimed to be minimal.

Run the commands below from `article/code/exact/`; relative `--out` paths are then created in that
folder, and `Custos.csv` and `GWP.csv` are read from `data/`:

```bash
python exato_dp.py --Kmax 13 --out out_dp
python exato_k2_enum.py --out out_K2_enum
python exato_enum_k.py --K 3 --out out_K3_enum --semente out_K2_enum/frente_exata_K2_enum.csv
python exato_enum_k.py --K 4 --out out_K4_enum --semente out_K3_enum/frente_exata_K3_enum.csv
python extremos_K.py --out extremos_K.csv
V=../../exact/verification
python conferir_dp.py --dp ../../exact/fronts \
    --ref 2=$V/enumeration/frente_exata_K2_enum.csv 3=$V/enumeration/frente_exata_K3_enum.csv \
          4=$V/enumeration/frente_exata_K4_enum.csv 13=$V/pareto_sum_K13.csv \
    --extremos $V/extremos_K_v3.csv \
    --guia 2=$V/guide/guia_K2.csv 5=$V/guide/guia_K5.csv 13=$V/guide/guia_K13.csv > conferencia.txt
python teste_dp/forca_bruta.py sinteticos --n-inst 16 --seed 99
python teste_dp/rev_nforn_minimo.py
```

On Windows, the `article/code/exact/conferir_dp.py` command above reproduces
`article/exact/verification/conferencia.txt` byte for byte (the file has Windows line endings).
`article/code/exact/teste_dp/forca_bruta.py` writes to `article/code/exact/teste_dp/fb_saida/`; the
other subcommands (`sinteticos` with the default 320 instances, `real`, `amostra`) are listed in its
docstring.

## 6. Running time

Three measurements (Section IV-G and Table 11 of the article), all on 2026-12-09 on the workstation
described in the article, with MATLAB R2021a; times of day are local time (Brasília, UTC−3):

- **Cost of one evaluation** (part A of `article/code/matlab/Tempo_R1.m` and
  `article/code/matlab/Tempo_R1b.m`) and **master–slave MO-MC-SHADE** (part C, 30 runs of 20,500
  evaluations per session: 5 numbers of workers × 2 values of M × 3 delays), in two sessions
  (15:50–16:13 and 18:00–18:24): `article/runs/timing/evaluation_and_parallel/session1/` and
  `article/runs/timing/evaluation_and_parallel/session2/` (`tempo_avaliacao.csv`,
  `tempo_paralelo.csv`, `log_tempo.txt`). Part C records times and memory use, but not
  approximations. Table 11(a) takes the minimum of the six repetitions of the two sessions; Fig. 7
  shows the geometric mean of the two sessions with their range.
- **Complete runs** of the eleven algorithms, seeds 1 to 5, five runs at a time (group `tempo` of
  `article/code/matlab/Revisao_R1x.m`, started by `article/code/matlab/rodar_tempo.m` and
  `article/code/matlab/rodar_tempo_b.m`): `article/runs/timing/complete_runs/session1/` (K = 13, 5,
  2; 13:48–15:50) and `article/runs/timing/complete_runs/session2/` (K = 13, 5; 16:14–17:05). The
  `log.txt` of each folder gives the start of the session and the duration of each configuration,
  in the order in which they ran. Other computations ran on the workstation during both sessions.
  In session 1, heavier computations coincided with all runs for K = 13 (13:50–14:05) and with the
  first 9 of the 11 configurations of K = 5 (14:05–14:39); the last two configurations of K = 5,
  NSGA-II and MOEA/D (14:39–14:44), and the runs for K = 2 (14:44–15:50) ran alongside shorter
  jobs only, as did session 2. All runs for K = 13 and K = 5 were therefore repeated in session 2.
  Table 11(b) uses K = 2 from session 1 and K = 5 and 13 from session 2;
  `article/code/python/montar_tempo_final.py` assembles this set from the two sessions.
  Between the two sessions, the median time of each of the eleven algorithms for K = 5 changed by a
  factor of at most 1.54, and the article does not interpret differences in wall-clock time between
  algorithms smaller than a factor of about 1.6.

`article/code/python/tempo_r1.py` computes `article/results/timing/` from these files (step 6 of
`article/code/python/reproduzir.sh`).

## 7. MO-SMAC-PE

MO-SMAC-PE was run once per regime with 5,000 evaluations by `code/python/mosmac_reo.py` (SMAC3
2.4.0, hyperparameter-optimization facade with random-forest surrogate, ParEGO with ρ = 0.05, at
most 10 incumbents, seed 42; repair R0 inside the objective for K = 5). Its approximations are
`results/Fronteira_Pareto_MOSMAC_base5000.csv` (K = 13) and
`results/Fronteira_Pareto_MOSMAC_k5_5000.csv` (K = 5), and its run histories are in
`results/mosmac_5000/`. The column `Tempo_Total_Segundos` of the two CSV files is not a running time
(see `ERRATA.md`, item 7). The times of the article are computed from the run histories by the
command below, run from the repository root:

```bash
python article/code/python/smac_tempo.py results/mosmac_5000/base5000/runhistory.json results/mosmac_5000/k5_5000/runhistory.json
```

It prints, for K = 13 and K = 5, a wall-clock time of 74,251.2 s and 74,163.6 s (sum of the
intervals between consecutive evaluations, excluding 1 and 5 pauses longer than 300 s between
resumed sessions) and a total evaluation time of 0.442 s and 3.562 s. The cumulative time recorded
by SMAC in `optimization.json` (`used_walltime`: 74,343 s and 80,024 s) is 92 s and 5,860 s longer
than these wall-clock times: it counts some time outside the intervals between recorded evaluations,
but not the whole pauses between sessions (133,647 s and 11,140 s).
`article/code/python/tabelas_r1.py` uses the first two values (constant `TEMPO_SMAC`).

## 8. How to reproduce

**Python analysis** (Python 3.14.6 with the versions of `article/code/python/requirements.txt`,
which is not the file `code/python/requirements.txt` of the first version). From the repository
root:

```bash
pip install -r article/code/python/requirements.txt
bash article/code/python/reproduzir.sh <new output folder>
```

`article/code/python/reproduzir.sh` (Git Bash on Windows, Linux or macOS; it can be called from any
folder) recomputes from the stored runs, in ten steps: indicators (`metricas_execucoes.csv`),
statistics (`estat/`), factorial (`fatorial/`), deterministic baselines (`det/`), consolidation
(`cons/`), timing (`tempo/`), tables (`tab/`), figures (`fig/`), diagnostics (`diagnostics/`) and
regions (`regions/`). With the versions of `article/code/python/requirements.txt` on Windows,
`metricas_execucoes.csv` is identical byte for byte to `article/results/metrics/metricas_todas.csv`,
and every other output that has a file of the same name in `article/results/` is identical byte for
byte to it, including the PNG figures, except the times of the AHP-, PROMETHEE- and ELECTRE-type
rules in `det/deterministicos.csv` and `tab/tab_deterministic.tex`, which are measured anew. Table 11
comes out as `tempo/tab_timing.tex`, identical to `article/results/timing/tab_timing.tex` and to
`article/results/tables/tab_timing.tex`, and the log `tempo/log.txt` is identical to
`article/results/timing/log.txt`. The other outputs are not stored in `article/results/`:
`tab/exatas_resumo.csv` (an auxiliary summary of the exact fronts behind Table 2),
`faixas_reparo.txt` (the ranges of the repair diagnostics quoted in the text), `tempo_ck/` (the 33
checkpoints behind Table 11(b), copied by `article/code/python/montar_tempo_final.py` and identical
to those of `article/runs/timing/complete_runs/`) and the `*.log` files of the steps. The tables in
`article/results/tables/` are the generated versions; four of them were edited by hand in the article
(`article/results/tables/README.md`). The approximations of `article/runs/approximations/` are
rebuilt, from `article/code/python/`, by

```bash
python exportar_aproximacoes.py --out <new folder> \
    --fonte est=../../../results/estatistica_out --fonte abl=../../../results/ablacao_out \
    --fonte comp=../../runs/comp --fonte fat=../../runs/fat --fonte rep=../../runs/rep \
    --fonte enc=../../runs/enc --fonte extra=../../runs/extra --fonte cong=../../runs/cong \
    --fonte repx=../../runs/repx --fonte diag=../../runs/diag --fonte fatdiag=../../runs/fatdiag \
    --fonte timing_session1=../../runs/timing/complete_runs/session1 \
    --fonte timing_session2=../../runs/timing/complete_runs/session2
```

**MATLAB runs** (MATLAB R2021a with the Parallel Computing and Statistics toolboxes; details in
`article/code/matlab/README.md`). Copy `data/Custos.csv` and `data/GWP.csv` into
`article/code/matlab/` and run the queues from that folder, for example
`cd article/code/matlab` and then `matlab -batch rodar_r1` (then `rodar_r1b` and `rodar_r1x`). Each
group writes its checkpoints to an `out_*` folder in `article/code/matlab/` and skips checkpoints
that already exist. The `rodar_*.m` scripts change to their own folder; `article/code/matlab/Tempo_R1.m`,
`article/code/matlab/Tempo_R1b.m`, `article/code/matlab/Revisao_R1.m` and `article/code/matlab/Revisao_R1x.m` read the data from, and write to, the current
folder. The variable `R1_WORKERS` only sets the size of the parallel pool: every run restarts the
generator with `rng(s, 'twister')`, and runs with 1 worker reproduce bit for bit those made with 11.
The queues set it to the smaller of 11 and the number of physical cores; the group `tempo` uses 5
workers by design, and part C of `article/code/matlab/Tempo_R1.m` and `article/code/matlab/Tempo_R1b.m` opens pools of up to 12 workers. If a
group fails, the queue goes on with the next one and ends with an error that lists the failed groups,
so that `matlab -batch` returns a nonzero exit code. A single run can be repeated in about 20 s, from
`article/code/matlab/` in MATLAB:

```matlab
setenv('R1_GROUP','comp'); setenv('R1_OUT','out_check'); setenv('R1_KLIST','13'); setenv('R1_SEEDS','1'); setenv('R1_TECHS','MOSHADE'); setenv('R1_WORKERS','1'); Revisao_R1
```

which writes `out_check/ck_K13_MOSHADE.mat` with the same run as seed 1 of
`article/runs/comp/ck_K13_MOSHADE.mat` (the variables `R1_*` are described in
`article/code/matlab/README.md`). The timing scripts (`rodar_tempo`, `Tempo_R1`, then
`rodar_tempo_b`, `Tempo_R1b`) must run with no other load on the machine. The runs of the first
version are produced by `code/matlab/Estatistica_REO_V5.m` (`est`) and `code/matlab/Ablacao_REO_V6.m`
(`abl`); see `code/README.md`.

**Exact fronts and verification**: Section 5 above (Python 3.14 with NumPy; the MILP extremes need
SciPy 1.18 with HiGHS).

## 9. Limitations of this material

- The checkpoints of the first version store no decision vectors. The assignments of the 360 runs of
  `est` and the 180 runs of `abl` that the article reproduced are available through their
  repetitions `diag` and `fatdiag`; the other 630 runs of the first version (450 of `abl`: GDE3,
  MC-NSGA-II with M = 1 and 4, MO-MC-SHADE with M = 2 and 8; and 180 that the article does not
  use: `est:MOPSO` and `abl:MC_MOPSO`) have objective vectors only.
- The 60 master–slave timing runs (part C of Section 6) record their times and memory use but not
  their approximations.
- The factorial cell `FAT_rand1_fixed_clip_M1` is equivalent to GDE3 (`abl:GDE3`) but not identical
  to it run by run (Section 3).
- Four tables of the article were edited by hand after generation, and Table 1 was written by hand
  (`article/results/tables/README.md`).
- The running times of the AHP-, PROMETHEE- and ELECTRE-type rules are measured at each run of
  `article/code/python/deterministicos_r1.py` and change from run to run.
- The generator of the 13 × 500 instance is not included; `data/Metadados_Geracao.xlsx` documents
  its configuration, seeds, anchors and outliers.
- `article/results/metrics/metricas_todas.csv` contains 180 rows of the first version (`est:MOPSO`,
  `abl:MC_MOPSO`) that belong to no test family.
- The timing measurements depend on the machine and on the assignment of processes to performance
  and efficiency cores (Section IV-G of the article).
