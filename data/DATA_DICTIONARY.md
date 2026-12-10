# Data dictionary

The files described here are in the folder `data/`; paths are given from the root of the
repository. All matrices are plain CSV: separator `,`, decimal point `.`, UTF-8, no quoting.
Do **not** open-and-save these files in a locale that uses `;`/`,` (e.g. Excel in
pt-BR), as it will corrupt the separators.

## `data/Custos.csv` and `data/GWP.csv` — expanded dataset (13 × 500)

| Element | Description |
|---|---|
| Rows | 1 header + **13 inputs** (materials/processes), one row each. |
| Column 1 | `Material` — input name (see list below). |
| Columns 2–501 | **500 candidate suppliers**, named `Fornecedor NNN (REGION)`. |
| Values in `data/Custos.csv` | **Cost** of the input from that supplier, per kg of REO (currency units). |
| Values in `data/GWP.csv` | **Global Warming Potential** of the input from that supplier, in kg CO₂-eq per kg of REO (IPCC GWP-100). |

**Suppliers / regions.** The 500 suppliers are four regions of 125 each, encoded in
the column name:

| Columns | Region tag | Meaning |
|---|---|---|
| 2–126   | `CN-NM` | Inner Mongolia, China |
| 127–251 | `RER` | Europe |
| 252–376 | `RoW` | Rest of the World |
| 377–501 | `CN-NM ADAPTADO BR` | Brazilian adaptation of the Chinese process, with a cleaner electricity mix |

**Anchors.** The first supplier of each region (columns 2, 127, 252, 377 → suppliers
001, 126, 251, 376) reproduces the corresponding column of the original 13×4 matrix
(costs exactly; GWP rounded to 10⁻⁹, the resolution of `data/GWP.csv`). These are the real LCA anchor
points; the remaining 496 suppliers are
synthetic (statistically-controlled expansion).

**The 13 inputs** (column 1, in row order): `Blasting` · `Fatty acid` · `Fatty alcohol` ·
`Hard coal` · `Mine infrastructure - iron` · `Rare earth tailings` ·
`Recultivation - iron mine` · `Sodium hydroxide - without water - in 50% solution state` ·
`Sodium silicate - spray powder 80%` · `Steel - chromium steel 18/8` · `Diesel` ·
`Electricity` · `Wastewater`.

Two inputs are **degenerate by design**: *Rare earth tailings* has GWP = 0 for all
suppliers, and *Wastewater* has cost = 0. These are intentional and must not be "cleaned".

## `data/Custos_Original.csv` and `data/GWP_Original.csv` — original dataset (13 × 4)

Same layout, but only the four real supply regions, in the columns
`Fornecedor 1 (CN-NM)`, `Fornecedor 2 (RER)`, `Fornecedor 3 (RoW)` and
`Fornecedor 4 (CN-NM ADAPTADO BR)`. This is the baseline the expansion is anchored on.

## `data/Metadados_Geracao.xlsx` — generation metadata

Sheets document the expansion: `Config_Global` (generation timestamp; random seeds
**cost = 42**, **GWP = 24**; target correlation **ρ = −0.75** within region; 125
suppliers/region; anchor positions 1/126/251/376; σ bounds and outlier settings),
`Resumo_Materiais` (per-input summary, including σ and the observed within-region
correlation), `Ancoras_Preservadas` (preserved anchors), and `Outliers_Custo` and
`Outliers_GWP` (the intentionally injected cost and GWP outliers).

## Generation method (summary)

The 496 non-anchor suppliers per input are drawn log-normally in log-space around the regional
anchor, with a standard deviation per input equal to 1.5 times the standard deviation of the log
anchors across the four regions, clipped to [0.08, 0.30]; cost and GWP are correlated (target ρ =
−0.75) by bivariate conditional sampling within each region. The observed within-region correlation
between log cost and log GWP, averaged over the four regions, lies between −0.77 and −0.66 for every
nondegenerate input. Ten cost outliers and ten GWP outliers per input (five low and five high each)
are injected on purpose, at about 2.4 to 3.6 standard deviations from the regional anchor in log
space; the degenerate inputs receive outliers only in their nonzero objective (rare earth tailings:
cost only; wastewater: GWP only; 120 cost and 120 GWP outliers in total), and in Blasting and Diesel
one supplier carries both a cost and a GWP outlier. The method is described in Section III-E of the
article that accompanies version 2.0.0 of this package and in the dissertation (Chapter 3).

## Provenance / licensing of the underlying LCA figures

The original 13×4 values derive from a Life Cycle Assessment inventory (EcoInvent
database via SimaPro, IPCC GWP-100). Only the **aggregated** cost/GWP figures are
distributed here under CC BY 4.0; the **raw EcoInvent database is not included** and
requires its own license. Users intending to reproduce or extend the LCA inventory
must obtain EcoInvent/SimaPro access independently.
