# -*- coding: utf-8 -*-
"""Analise do ESTUDO DE ABLACAO (Ablacao_REO_V6) integrada a validacao
estatistica anterior (Estatistica_REO_V5).

Junta ablacao_out/ablacao_resultados.csv (8 configs novas x 30 sementes x K)
com estatistica_out/estatistica_resultados.csv (5 tecnicas x 30 sementes x K).
Mesmas sementes rng(s) nos dois experimentos => desenho PAREADO tambem ENTRE
experimentos. Convencoes identicas ao testes_significancia.py: HV como fracao
do HV da frente exata irrestrita (1918 pts), normalizacao pela amplitude da
frente exata, ponto de referencia (1.1, 1.1).

Package (v2.0.0): python code/python/analise_ablacao.py [--out <folder>], from any folder. Reads
results/ablacao_out/ablacao_resultados.csv, results/estatistica_out/estatistica_resultados.csv,
data/Custos.csv and data/GWP.csv (paths from the repository root) and writes the files below to
--out (default: analise_ablacao_out in the current folder), never into results/.

Saidas (em --out):
  _ablacao_resumo.csv      mediana/IQR/posto medio das 13 configs x 3 K
  _ablacao_contrastes.csv  contrastes planejados (Wilcoxon pareado + Holm por K)
  _ablacao_friedman.csv    omnibus da escada completa
  tab_ablacao.tex          tabela LaTeX da escada (agrupada por familia)
  fig12_ablacao_msweep.png varredura de M no MO-MC-SHADE (+ linha MCDE)
  fig13_ablacao_enxertos.png enxertos multi-child nos classicos
"""
import argparse, csv, itertools
import numpy as np
import pandas as pd
from scipy import stats
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

RAIZ = Path(__file__).resolve().parents[2]  # repository root
DADOS = RAIZ / "data"
ABLDIR = RAIZ / "results" / "ablacao_out"      # input: ablacao_resultados.csv
ESTDIR = RAIZ / "results" / "estatistica_out"  # input: estatistica_resultados.csv
_ap = argparse.ArgumentParser(description="Analysis of the multi-child ablation of the dissertation")
_ap.add_argument("--out", default="analise_ablacao_out", help="output folder (created if absent)")
OUT = Path(_ap.parse_args().out)
OUT.mkdir(parents=True, exist_ok=True)

KS = [2, 5, 13]
NSEEDS = 30

# escada completa, agrupada por familia (ordem de exibicao)
FAMILIAS = [
    ("Linha DE / MCDE", ["GDE3", "MO_MCDE_M1", "MO_MCDE"]),
    ("Linha SHADE (varredura de M)", ["MO_MCSHADE_M1", "MO_MCSHADE_M2", "MO_MCSHADE", "MO_MCSHADE_M8"]),
    ("Enxertos em cl\u00e1ssicos", ["NSGA2", "MC_NSGA2_M1", "MC_NSGA2", "MOPSO", "MC_MOPSO"]),
    ("Refer\u00eancia", ["MOEAD_AV"]),
]
TECHS = [t for _, ts in FAMILIAS for t in ts]

LABEL = {
    "GDE3": "GDE3 (DE cl\u00e1ssico, $M{=}1$)",
    "MO_MCDE_M1": "MO-MCDE ($M{=}1$)",
    "MO_MCDE": "MO-MCDE ($M{=}4$)",
    "MO_MCSHADE_M1": "MO-MC-SHADE ($M{=}1$)",
    "MO_MCSHADE_M2": "MO-MC-SHADE ($M{=}2$)",
    "MO_MCSHADE": "MO-MC-SHADE ($M{=}4$)",
    "MO_MCSHADE_M8": "MO-MC-SHADE ($M{=}8$)",
    "NSGA2": "NSGA-II",
    "MC_NSGA2_M1": "MC-NSGA-II ($M{=}1$)",
    "MC_NSGA2": "MC-NSGA-II ($M{=}4$)",
    "MOPSO": "MOPSO",
    "MC_MOPSO": "MC-MOPSO ($M{=}4$)",
    "MOEAD_AV": "MOEA/D-AV",
}

# contrastes planejados: (nome, A, B, o que isola)
CONTRASTES = [
    ("C1", "GDE3",          "MO_MCDE_M1",    "parametrizacao MCDE (dithering F, Cr=0,85) vs DE classico"),
    ("C2", "MO_MCDE_M1",    "MO_MCDE",       "multi-child na linha MCDE (M=1 -> 4)"),
    ("C3", "MO_MCSHADE_M1", "MO_MCSHADE",    "multi-child na linha SHADE (M=1 -> 4)"),
    ("C4", "GDE3",          "MO_MCSHADE_M1", "adaptacao SHADE (current-to-pbest + memoria) vs DE classico"),
    ("C5", "NSGA2",         "MC_NSGA2_M1",   "mascara/mutacao por candidato (sem multi-child)"),
    ("C6", "MC_NSGA2_M1",   "MC_NSGA2",      "multi-child no NSGA-II (M=1 -> 4)"),
    ("C7", "MOPSO",         "MC_MOPSO",      "multi-child no MOPSO"),
    ("C8", "MO_MCSHADE_M2", "MO_MCSHADE",    "varredura de M (2 -> 4)"),
    ("C9", "MO_MCSHADE",    "MO_MCSHADE_M8", "varredura de M (4 -> 8)"),
    ("C10", "MO_MCSHADE_M1", "MO_MCSHADE_M8", "extremos da varredura de M (1 -> 8)"),
]

CORES = {"GDE3": "#9E9E9E", "MO_MCDE_M1": "#66B2A6", "MO_MCDE": "#0B7A6B",
         "MO_MCSHADE_M1": "#F2B27E", "MO_MCSHADE_M2": "#EE9440",
         "MO_MCSHADE": "#E8730C", "MO_MCSHADE_M8": "#A34F06",
         "NSGA2": "#4D4D4D", "MC_NSGA2_M1": "#8C8C8C", "MC_NSGA2": "#1A1A1A",
         "MOPSO": "#7A5C99", "MC_MOPSO": "#4E3A66", "MOEAD_AV": "#8C6D1F"}

# ---------- frente exata (convencao identica ao testes_significancia.py) ----------
def ler(nome):
    L = [r for r in csv.reader(open(DADOS / nome, encoding="utf-8-sig")) if r]
    return np.array([[float(x) for x in r[1:]] for r in L[1:]])

def pf(P):
    if len(P) == 0: return P
    p = P[np.lexsort((P[:, 1], P[:, 0]))]; out = []; b = np.inf
    for q in p:
        if q[1] < b - 1e-12: out.append(q); b = q[1]
    return np.array(out)

MC, MG = ler("Custos.csv"), ler("GWP.csv")
front = np.array([[0., 0.]])
for i in range(MC.shape[0]):
    loc = pf(np.column_stack([MC[i], MG[i]]))
    front = pf((front[:, None, :] + loc[None, :, :]).reshape(-1, 2))
cmin, cmax = front[:, 0].min(), front[:, 0].max()
gmin, gmax = front[:, 1].min(), front[:, 1].max()
def norm(P):
    o = P.astype(float).copy()
    o[:, 0] = (o[:, 0] - cmin) / (cmax - cmin)
    o[:, 1] = (o[:, 1] - gmin) / (gmax - gmin)
    return o
frontN = norm(front); REF = np.array([1.1, 1.1])
def hv(P):
    P = P[(P[:, 0] < REF[0]) & (P[:, 1] < REF[1])]
    if len(P) == 0: return 0.0
    P = pf(P); P = P[np.argsort(P[:, 0])]; h = 0.0; ly = REF[1]
    for x, y in P: h += (REF[0] - x) * (ly - y); ly = y
    return h
HVX = hv(frontN)

# ---------- carga e uniao dos dois experimentos ----------
dfA = pd.read_csv(ABLDIR / "ablacao_resultados.csv")
dfE = pd.read_csv(ESTDIR / "estatistica_resultados.csv")
# guarda contra colisao (K, Algoritmo, Rep): precedencia do experimento anterior
chavesE = set(map(tuple, dfE[["K", "Algoritmo", "Rep"]].drop_duplicates().values))
antes = len(dfA)
dfA = dfA[~dfA[["K", "Algoritmo", "Rep"]].apply(tuple, axis=1).isin(chavesE)]
if len(dfA) != antes:
    print(f"[aviso] {antes - len(dfA)} linhas da ablacao descartadas por colisao com estatistica_out")
df = pd.concat([dfE, dfA], ignore_index=True)

# ---------- HV por (K, tecnica, semente) ----------
HV = {}
faltas = []
for K in KS:
    for t in TECHS:
        sub = df[(df["K"] == K) & (df["Algoritmo"] == t)]
        vals = np.full(NSEEDS, np.nan)
        for rep, g in sub.groupby("Rep"):
            P = norm(g[["Custo_Total", "Impacto_Ambiental"]].values.astype(float))
            vals[int(rep) - 1] = hv(P) / HVX
        HV[(K, t)] = vals
        n_ok = int(np.sum(~np.isnan(vals)))
        if n_ok < NSEEDS:
            faltas.append((K, t, n_ok))
if faltas:
    print("[ATENCAO] pares incompletos:", faltas)

# ---------- resumo + omnibus da escada completa ----------
resumo, friedman = [], []
for K in KS:
    M = np.column_stack([HV[(K, t)] for t in TECHS])
    ranks = np.apply_along_axis(lambda r: stats.rankdata(-r), 1, M)
    meanrank = ranks.mean(axis=0)
    chi2, p = stats.friedmanchisquare(*[M[:, j] for j in range(len(TECHS))])
    friedman.append({"K": K, "n_tecnicas": len(TECHS), "Friedman_chi2": chi2, "Friedman_p": p})
    for j, t in enumerate(TECHS):
        v = HV[(K, t)]
        resumo.append({"K": K, "Config": t, "Tecnica": LABEL[t],
                       "HV_mediana": np.median(v),
                       "HV_IQR": np.percentile(v, 75) - np.percentile(v, 25),
                       "HV_media": v.mean(), "HV_std": v.std(ddof=1),
                       "posto_medio": meanrank[j]})

# ---------- contrastes planejados (pareados; Holm por K sobre a familia de 10) ----------
contrastes = []
for K in KS:
    praw = []
    linhas = []
    for cid, a, b, oque in CONTRASTES:
        va, vb = HV[(K, a)], HV[(K, b)]
        try:
            _, pw = stats.wilcoxon(va, vb, zero_method="wilcox")
        except ValueError:
            pw = 1.0
        praw.append(pw)
        linhas.append({"K": K, "Contraste": cid, "A": a, "B": b, "isola": oque,
                       "HV_med_A": np.median(va), "HV_med_B": np.median(vb),
                       "delta_mediana_B_menos_A": np.median(vb) - np.median(va),
                       "Wilcoxon_p": pw})
    order = np.argsort(praw); m = len(praw); padj = np.empty(m); run_max = 0.0
    for rank, idx in enumerate(order):
        val = (m - rank) * praw[idx]
        run_max = max(run_max, min(val, 1.0)); padj[idx] = run_max
    for i, ln in enumerate(linhas):
        ln["p_Holm"] = padj[i]
        ln["signif_0.05"] = padj[i] < 0.05
        d = ln["delta_mediana_B_menos_A"]
        ln["direcao"] = ("B melhor" if d > 0 else "A melhor" if d < 0 else "empate") if ln["signif_0.05"] else "sem diferenca signif."
        contrastes.append(ln)

Rres = pd.DataFrame(resumo); Rfr = pd.DataFrame(friedman); Rcon = pd.DataFrame(contrastes)
Rres.to_csv(OUT / "_ablacao_resumo.csv", index=False)
Rfr.to_csv(OUT / "_ablacao_friedman.csv", index=False)
Rcon.to_csv(OUT / "_ablacao_contrastes.csv", index=False)

pd.set_option("display.float_format", lambda x: f"{x:.4f}")
print("=== Frente exata:", len(front), "pts | HV exato", round(HVX, 4), "===\n")
print("ESCADA COMPLETA (mediana HV | posto medio) por K:\n")
for K in KS:
    sub = Rres[Rres["K"] == K].sort_values("posto_medio")
    print(f"--- K = {K} ---")
    for _, r in sub.iterrows():
        print(f"  {r['Config']:<15} HV med {r['HV_mediana']:.4f}  IQR {r['HV_IQR']:.4f}  posto {r['posto_medio']:.2f}")
print("\nFRIEDMAN omnibus (13 configs):"); print(Rfr.to_string(index=False))
print("\nCONTRASTES PLANEJADOS (Wilcoxon pareado, Holm por K):\n")
print(Rcon[["K", "Contraste", "A", "B", "HV_med_A", "HV_med_B", "p_Holm", "direcao"]].to_string(index=False))

# ---------- tabela LaTeX da escada ----------
def fmt(v, iqr): return f"{v:.4f}\\,({iqr:.4f})"
linhas_tex = []
for fam, ts in FAMILIAS:
    linhas_tex.append(f"\\multicolumn{{4}}{{l}}{{\\emph{{{fam}}}}}\\\\")
    for t in ts:
        cells = []
        for K in KS:
            r = Rres[(Rres["K"] == K) & (Rres["Config"] == t)].iloc[0]
            best = Rres[Rres["K"] == K]["HV_mediana"].max()
            cell = fmt(r["HV_mediana"], r["HV_IQR"])
            if abs(r["HV_mediana"] - best) < 1e-9: cell = "\\textbf{" + cell + "}"
            cells.append(cell)
        linhas_tex.append(f"\\quad {LABEL[t]} & " + " & ".join(cells) + "\\\\")
tex = f"""\\begin{{table}}[htbp]
\\centering
\\caption{{Estudo de ablação: mediana do hipervolume em 30 execuções por configuração.}}
\\label{{tab:ablacao}}
\\small
\\begin{{tabular}}{{lrrr}}
\\hline
Configuração & $K=2$ & $K=5$ & $K=13$\\\\ \\hline
{chr(10).join(linhas_tex)}
\\hline
\\end{{tabular}}
\\fonte{{Elaborado pelo autor. Intervalo interquartil entre parênteses; melhor mediana por $K$ em negrito. Orçamento idêntico de $10^6$ avaliações e mesmas 30 sementes em todas as configurações.}}
\\end{{table}}
"""
(OUT / "tab_ablacao.tex").write_text(tex, encoding="utf-8", newline="\n")
print("\n[gerado tab_ablacao.tex]")

# ---------- fig12: varredura de M ----------
fig, axes = plt.subplots(1, 3, figsize=(11, 3.8))
MS = [1, 2, 4, 8]
SH = ["MO_MCSHADE_M1", "MO_MCSHADE_M2", "MO_MCSHADE", "MO_MCSHADE_M8"]
for ax, K in zip(axes, KS):
    med_sh = [np.median(HV[(K, t)]) for t in SH]
    q1_sh = [np.percentile(HV[(K, t)], 25) for t in SH]
    q3_sh = [np.percentile(HV[(K, t)], 75) for t in SH]
    ax.fill_between(MS, q1_sh, q3_sh, color="#E8730C", alpha=0.18)
    ax.plot(MS, med_sh, "o-", color="#E8730C", label="MO-MC-SHADE")
    med_de = [np.median(HV[(K, "MO_MCDE_M1")]), np.median(HV[(K, "MO_MCDE")])]
    ax.plot([1, 4], med_de, "s--", color="#0B7A6B", label="MO-MCDE")
    ax.axhline(np.median(HV[(K, "GDE3")]), color="#9E9E9E", ls=":", lw=1.5, label="GDE3 ($M{=}1$)")
    ax.set_xscale("log", base=2); ax.set_xticks(MS); ax.set_xticklabels(MS)
    ax.set_xlabel("$M$ (filhos por pai)"); ax.set_title(f"$K = {K}$")
    ax.grid(True, alpha=0.25)
    if ax is axes[0]:
        ax.set_ylabel("HV mediano (fração do exato)"); ax.legend(fontsize=8)
fig.tight_layout()
fig.savefig(OUT / "fig12_ablacao_msweep.png", dpi=200)
plt.close(fig)
print("[gerado fig12_ablacao_msweep.png]")

# ---------- fig13: enxertos nos classicos ----------
GR = ["NSGA2", "MC_NSGA2_M1", "MC_NSGA2", "MOPSO", "MC_MOPSO"]
fig, axes = plt.subplots(1, 3, figsize=(11, 4.0), sharey=False)
for ax, K in zip(axes, KS):
    data = [HV[(K, t)] for t in GR]
    bp = ax.boxplot(data, patch_artist=True, widths=0.6, showfliers=True)
    for patch, t in zip(bp["boxes"], GR):
        patch.set_facecolor(CORES[t]); patch.set_alpha(0.75)
    for med in bp["medians"]: med.set_color("white")
    ax.set_xticks(range(1, len(GR) + 1))
    ax.set_xticklabels(["NSGA-II", "MC-NSGA-II\n$M{=}1$", "MC-NSGA-II\n$M{=}4$", "MOPSO", "MC-MOPSO\n$M{=}4$"], fontsize=7)
    ax.set_title(f"$K = {K}$"); ax.grid(True, axis="y", alpha=0.25)
    if ax is axes[0]: ax.set_ylabel("Hipervolume (fração do exato)")
fig.tight_layout()
fig.savefig(OUT / "fig13_ablacao_enxertos.png", dpi=200)
plt.close(fig)
print("[gerado fig13_ablacao_enxertos.png]")
