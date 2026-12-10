# Multi-objective supplier selection for rare-earth-oxide production — dataset and code

[![DOI](https://img.shields.io/badge/DOI-10.5281%2Fzenodo.21481073-blue.svg)](https://doi.org/10.5281/zenodo.21481073)
[![License: MIT](https://img.shields.io/badge/Code%20License-MIT-yellow.svg)](LICENSE)
[![License: CC BY 4.0](https://img.shields.io/badge/Data%20License-CC%20BY%204.0-lightgrey.svg)](LICENSE-DATA.md)

Open dataset and code for the bi-objective supplier selection problem (total cost versus total
global warming potential, GWP) in the production of rare earth oxides (REO): 13 inputs, each with
500 candidate suppliers, expanded from a 13 × 4 life cycle inventory. Authors: **Mateus Crepaldi
da Silva** (Graduate Program in Computer Science, PPGCC, State University of Maringá, UEM, Brazil),
**Giancarlo Alfonso Lovón Canchumani** (Federal University of Paraná, UFPR, Brazil) and
**Rodrigo Clemente Thom de Souza** (UEM and UFPR, Brazil; supervisor of the master's dissertation
of the first version).

The DOI above is the concept DOI; it resolves to the latest version.

## Versions

- **v2.0.1** (2026-12-10, this version) corrects the documentation of v2.0.0: the description of
  the sessions of the timed complete runs, the numbering of the tables of the article (Table 1 to
  Table 15, as printed) and the description of what the master–slave timing runs record. Data and
  results are unchanged, and the code changes only in two docstrings (see
  [`CHANGELOG.md`](CHANGELOG.md)).
- **v2.0.0** (2026-12-09) accompanies the article
  M. Crepaldi da Silva, G. A. Lovón Canchumani, and R. C. Thom de Souza, "Multi-Child Differential
  Evolution for Low-Carbon Rare Earth Supplier Selection: An Exact-Front Benchmark and Ablation
  Study," *IEEE Access* (under review).
  It adds the folder [`article/`](article/README.md): the exact Pareto fronts for K = 1, …, 13, the
  code of the dynamic program and of its verification, the MATLAB code and the checkpoints of the
  repeated runs made for the article, the approximation returned by every run of the quality
  experiments and of the timed complete runs as CSV (including the reused runs of the first
  version), the Python analysis code and all results, tables and figures. The 60 master–slave
  timing runs record their times and memory use but not their approximations, and the single runs
  (MO-SMAC-PE, lexicographic local search, MILP and scoring rules) are in `results/` and
  `article/results/deterministic/`. It also adds material of the first version that the article
  reuses or that the dissertation promised for a later version (see [`CHANGELOG.md`](CHANGELOG.md)).
- **v1.0.0** (July 2026) is the material of the master's dissertation *Multi-objective Optimization
  of the Rare Earth Supply Chain: Adaptive Multi-child Differential Evolution Approaches for the
  Trade-off between Costs and Decarbonization* (in Portuguese: *Otimização Multiobjetivo da Cadeia de
  Suprimentos de Terras Raras: Abordagens Baseadas em Evolução Diferencial Multi-child Adaptativa
  para o Balanço entre Custos e Descarbonização*), PPGCC/UEM, 2026. Its files are kept in v2.0.0;
  only the files listed in `CHANGELOG.md` were changed.

Defects of the first version, and the statements of its documentation that the article corrects,
are listed in [`ERRATA.md`](ERRATA.md).

## The problem in brief

One supplier is chosen for each of the **13 inputs**; total cost and total GWP, both referred to
1 kg of REO, are minimized.

- **Unconstrained regime.** The problem is separable, and its exact Pareto front follows from
  iterated Pareto sums of the per-input fronts: **1,918 nondominated points**, cost in
  [635.39, 7155.25] and GWP in [2.5956, 4.7994] kg CO₂-eq per kg of REO.
- **Consolidation regime.** At most **K** distinct suppliers may be used in the whole chain (a
  bi-objective variant of the *p*-median problem). The exact fronts for every K = 1, …, 13 were
  computed by dynamic programming over partitions of the inputs (`article/exact/`).

## Repository structure

```
.
├── data/                    Dataset: 13 × 500 matrices, original 13 × 4 inventory, generation metadata
│   └── DATA_DICTIONARY.md
├── article/                 Material of the article (v2.0.0); start at article/README.md
│   ├── exact/               Exact Pareto fronts for K = 1..13 and their verification
│   ├── runs/                Checkpoints (.mat) of the runs of the article; approximations as CSV (runs/approximations)
│   ├── results/             Indicators, statistical tests, tables, figures, timing
│   ├── code/                MATLAB experiments, Python analysis, dynamic program and verification
│   └── configurations.csv   Configuration names of the checkpoints, article labels and run counts
├── code/                    Code of the first version (dissertation); see code/README.md
│   ├── matlab/              Single-run benchmark, 30-run study, multi-child ablation (Ablacao_REO_V6.m)
│   └── python/              Metrics, significance tests, ablation analysis, MO-SMAC-PE script
├── results/                 Results of the first version
│   ├── estatistica_out/     30-run study: CSV and tests of v1.0.0, checkpoints added in v2.0.0
│   ├── ablacao_out/         Multi-child ablation of the dissertation (added in v2.0.0)
│   └── mosmac_5000/         SMAC3 run histories of the 5,000-evaluation MO-SMAC-PE runs (added in v2.0.0)
├── figures/                 Figures of the first version
├── CHANGELOG.md
├── ERRATA.md
├── CITATION.cff, .zenodo.json
├── LICENSE                  MIT (code)
└── LICENSE-DATA.md          CC BY 4.0 (data and results)
```

`data-availability-statement.md` is the data availability text of the dissertation (in Portuguese),
kept unchanged from v1.0.0.

## The dataset

- `data/Custos.csv`, `data/GWP.csv`: the **expanded synthetic** matrices, 13 rows (inputs) ×
  500 columns (candidate suppliers). Cost in currency units and GWP in kg CO₂-eq, both per kg of
  REO. Separator `,`, decimal point `.`, no quotes.
- `data/Custos_Original.csv`, `data/GWP_Original.csv`: the **original 13 × 4** inventory (four
  regional suppliers per input) on which the expansion is anchored.
- `data/Metadados_Geracao.xlsx`: generation metadata (random seeds, target correlation, region
  layout, preserved anchors, injected outliers).

The 500 suppliers form four regions of 125, encoded in each column name: `CN-NM` (Inner Mongolia,
China), `RER` (Europe), `RoW` (Rest of the World) and `CN-NM ADAPTADO BR` (Brazilian adaptation of
the Chinese process with a cleaner electricity mix). The first supplier of each region (suppliers
001, 126, 251 and 376) reproduces the corresponding values of the original 13 × 4 inventory (costs
exactly; GWP rounded to 10⁻⁹, the resolution of `data/GWP.csv`), so the original instance is nested
in the expanded one. The other suppliers were drawn by a bivariate parametric bootstrap in log
space, with a standard deviation per input clipped to [0.08, 0.30], a target within-region
correlation ρ = −0.75 between log cost and log GWP, and ten cost outliers and ten GWP outliers per
input (five low and five high); two inputs are degenerate by construction (rare earth tailings have
zero GWP and wastewater treatment has zero cost), and the degenerate inputs receive outliers only in
their nonzero objective (120 cost and 120 GWP outliers in total). Seeds: **cost = 42,
GWP = 24**. The expansion is a stress test with a known ground truth, not a sample of real
suppliers. See `data/DATA_DICTIONARY.md` and Section III-E of the article.

**Provenance.** The original 13 × 4 values derive from a life cycle inventory (Ecoinvent database,
version 3, processed in SimaPro, IPCC GWP 100-year method). Only the aggregated cost and GWP values
are distributed here; the Ecoinvent database itself is **not** included and requires a separate
license.

## Reproducing the article

See [`article/README.md`](article/README.md): map of every table and figure to its file and
script, the experiments and run counts, file formats, the exact fronts and their verification,
timing, and how to rerun everything. In short, all Python results are recomputed from the stored
runs by

```bash
pip install -r article/code/python/requirements.txt
bash article/code/python/reproduzir.sh <new output folder>
```

## Reproducing the dissertation (v1.0.0)

The conclusions of the v1 30-run study are superseded by the article; see `ERRATA.md`.

The first version benchmarked metaheuristics, simplified multi-criteria scoring rules and a
weighted-sum MILP in single runs (`results/Fronteira_Pareto_Global.xlsx` for the unconstrained
regime and `results/Fronteira_Pareto_Global_K5.xlsx` for K = 5), ran five stochastic techniques
30 times for K ∈ {2, 5, 13} (`results/estatistica_out/`), and ran a multi-child ablation
(`results/ablacao_out/`). The code is in `code/` (see `code/README.md`):

1. Single-run benchmark: `code/matlab/Master_Optimizer_REO_V5_MC.m` (MATLAB with the Parallel
   Computing, Optimization and Statistics toolboxes; run from a folder that contains `Custos.csv`
   and `GWP.csv`).
2. 30-run study: `code/matlab/Estatistica_REO_V5.m`, then `code/python/testes_significancia.py`.
3. Multi-child ablation: `code/matlab/Ablacao_REO_V6.m` (runs), then
   `code/python/analise_ablacao.py` (tests and figures of the dissertation).
4. Metrics: `code/python/analise_v5.py` and `code/python/analise_k5_run1.py`.
5. MO-SMAC-PE: `code/python/mosmac_reo.py` (official `smac` package, ParEGO variant).

## License

- **Code** (`code/`, `article/code/`): [MIT](LICENSE).
- **Data and results** (`data/`, `results/`, `figures/` and everything in `article/` outside
  `article/code/`): [Creative Commons Attribution 4.0 International (CC BY 4.0)](LICENSE-DATA.md).

The MIT license covers the code in this repository; the dataset and the results derived from it are
licensed separately under CC BY 4.0 (see `LICENSE-DATA.md`).

## How to cite

Please cite the article when it is published (until then, the reference above) and this package
through its concept DOI, **[10.5281/zenodo.21481073](https://doi.org/10.5281/zenodo.21481073)**. A
machine-readable citation is in [`CITATION.cff`](CITATION.cff).

## Funding

This study was financed in part by the Coordenação de Aperfeiçoamento de Pessoal de Nível Superior –
Brasil (CAPES) – Finance Code 001.

## Acknowledgments

All algorithms are the work of their original authors; references are given in the article and in
the dissertation. The MO-SMAC-PE runs rely on the official SMAC3 package. Claude (Anthropic) was
used to assist in developing the code that computed the exact fronts (`article/code/exact/`) and the
data-analysis scripts (`article/code/python/`), and in assembling this package and drafting its
documentation. The authors reviewed all content and take full responsibility for it.
