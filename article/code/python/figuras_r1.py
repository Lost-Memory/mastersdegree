"""Figuras da revisao R1 (IEEE Access), no estilo de Artigo_IEEE_Access/scripts/gerar_figuras_artigo.py.

Mantem as cores das figuras ja vistas (MO-MC-SHADE laranja, MO-MCDE verde-azulado, NSGA-II cinza,
MOEA/D marrom, MOPSO roxo, GDE3 cinza claro); sem titulo dentro da figura (so rotulos de painel K).
Cada figura e gerada so se os dados existirem. Grava em --figdir.

Uso: python figuras_r1.py --metricas m.csv --exato <pasta> --figdir <pasta> [--tempo <pasta out_tempo>]
       [--ck fonte=pasta ...] [--stats <pasta estatistica>]
  --exato accepts the package layout (<folder>/frente_exata_K{K}.csv; default
  article/exact/fronts) or the original one (<folder>/out_K{K}/frente_exata_K{K}.csv); the front
  of K = 1 is ignored.
"""
import argparse
import csv
import json
import re
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker
import matplotlib.ticker as mticker

from metricas_r1 import EXATO_PADRAO, Ref, carregar_exatas, hv2, ler_ck, metricas, nd2
from deterministicos_r1 import suportados

plt.rcParams.update({"font.size": 9, "axes.grid": True, "grid.alpha": 0.3, "font.family": "serif"})

PRINC = [("est:MO_MCSHADE", "MO-MC-SHADE", "#E8730C"), ("est:MO_MCDE", "MO-MCDE", "#0B7A6B"),
         ("abl:GDE3", "GDE3", "#9E9E9E"), ("comp:MOSHADE", "MO-SHADE", "#B03A2E"),
         ("comp:MOSADE", "MOSaDE", "#2E86C1"), ("comp:MOEADDE", "MOEA/D-DE", "#B7950B"),
         ("est:MOEAD_AV", "MOEA/D", "#8C6D1F"), ("est:NSGA2", "NSGA-II", "#4D4D4D"),
         ("comp:SPEA2", "SPEA2", "#17A589"), ("comp:SMSEMOA", "SMS-EMOA", "#5D6D7E"),
         ("comp:MOPSO_C", "MOPSO", "#7A5C99")]
KS = [2, 5, 13]


def carregar(met):
    df = pd.read_csv(met)
    df["chave"] = df["fonte"] + ":" + df["config"]
    return df


def serie(df, K, chave, m="HV"):
    s = df[(df.K == K) & (df.chave == chave)].sort_values("seed")[m].values
    return s


def fig_boxplot(df, figdir, m="HV", nome="fig_boxplot.png", ylab="HV (fraction of exact)"):
    fig, axes = plt.subplots(1, 3, figsize=(7.16, 2.9))
    for ax, K in zip(axes, KS):
        dados = [serie(df, K, c, m) for c, _, _ in PRINC]
        if any(len(d) == 0 for d in dados):
            plt.close(fig)
            print(f"[{nome}] faltam dados para K={K}")
            return
        bp = ax.boxplot(dados, patch_artist=True, widths=0.6, flierprops=dict(markersize=2.0))
        for patch, (_, _, cor) in zip(bp["boxes"], PRINC):
            patch.set_facecolor(cor)
            patch.set_alpha(0.75)
        for med in bp["medians"]:
            med.set_color("black")
        ax.set_xticks(range(1, len(PRINC) + 1))
        ax.set_xticklabels([r for _, r, _ in PRINC], rotation=55, ha="right", fontsize=6.5)
        ax.set_title(f"$K = {K}$", fontsize=9)
        ax.grid(True, axis="y", alpha=0.25)
        ax.grid(False, axis="x")
        if m != "HV":
            ax.set_yscale("log")
        if ax is axes[0]:
            ax.set_ylabel(ylab)
    fig.tight_layout()
    fig.savefig(figdir / nome, dpi=300)
    plt.close(fig)
    print(f"[ok] {nome}")


def fig_cd(statsdir, figdir, m="HV"):
    """Diagrama de diferenca critica (Nemenyi) por K, familia principal."""
    """Layout de Demsar (2006): eixo de postos medios (1 = melhor, a esquerda), metade melhor rotulada
    a esquerda e metade pior a direita; barras grossas ligam grupos cuja amplitude de postos nao
    excede a diferenca critica de Nemenyi (cliques maximais de algoritmos consecutivos)."""
    res = pd.read_csv(statsdir / "resumo_testes.csv")
    tabs = {}
    for K in KS:
        arq = statsdir / f"principal_K{K}_{m}.csv"
        if not arq.exists():
            print("[fig_cd] faltam dados")
            return
        tabs[K] = pd.read_csv(arq).sort_values("posto_medio").reset_index(drop=True)
    cor = {r: c for _, r, c in PRINC}
    fig, axes = plt.subplots(len(KS), 1, figsize=(7.16, 1.85 * len(KS)))
    for ax, K in zip(axes, KS):
        t = tabs[K]
        k = len(t)
        r = t.posto_medio.values
        nomes = t.rotulo.values
        cd = float(res[(res.familia == "principal") & (res.K == K) & (res.metrica == m)].cd_nemenyi.iloc[0])
        x0, x1 = 0.25, 0.75

        def X(v):
            return x0 + (v - 1) / (k - 1) * (x1 - x0)

        ax.axis("off")
        ax.set_xlim(0, 1)
        # eixo e marcas
        ax.plot([x0, x1], [0, 0], color="k", lw=0.8)
        for v in range(1, k + 1):
            ax.plot([X(v)] * 2, [0, 0.12], color="k", lw=0.8)
            ax.text(X(v), 0.17, str(v), ha="center", va="bottom", fontsize=7)
        # barra da diferenca critica
        ax.plot([X(1), X(1 + cd)], [0.75, 0.75], color="k", lw=1.0)
        for xx in (X(1), X(1 + cd)):
            ax.plot([xx, xx], [0.68, 0.82], color="k", lw=1.0)
        ax.text((X(1) + X(1 + cd)) / 2, 0.86, f"CD = {cd:.2f}", ha="center", va="bottom", fontsize=7)
        ax.text(0.0, 0.45, f"$K = {K}$", ha="left", va="center", fontsize=9)
        # cliques maximais (algoritmos consecutivos com amplitude de postos <= CD)
        cliques, ult = [], -1
        for i in range(k):
            j = i
            while j + 1 < k and r[j + 1] - r[i] <= cd:
                j += 1
            if j > i and j > ult:
                cliques.append((i, j))
                ult = j
        yc = [-0.2 - 0.16 * c for c in range(len(cliques))]
        for (i, j), y in zip(cliques, yc):
            ax.plot([X(r[i]) - 0.004, X(r[j]) + 0.004], [y, y], color="k", lw=2.2, solid_capstyle="butt")
        ybase = (min(yc) if yc else 0) - 0.3
        metade = (k + 1) // 2
        passo = 0.3
        for i in range(k):
            c = cor.get(nomes[i], "k")
            if i < metade:
                y = ybase - passo * i
                xs = x0 - 0.03
                ax.plot([X(r[i]), X(r[i]), xs], [0, y, y], color=c, lw=0.8)
                ax.text(xs - 0.005, y, f"{nomes[i]} ({r[i]:.2f})", ha="right", va="center", fontsize=7)
            else:
                y = ybase - passo * (k - 1 - i)
                xs = x1 + 0.03
                ax.plot([X(r[i]), X(r[i]), xs], [0, y, y], color=c, lw=0.8)
                ax.text(xs + 0.005, y, f"({r[i]:.2f}) {nomes[i]}", ha="left", va="center", fontsize=7)
        ax.set_ylim(ybase - passo * (metade - 1) - 0.2, 1.1)
    fig.tight_layout(h_pad=0.4)
    nome = "fig_cd.png" if m == "HV" else f"fig_cd_{m.lower()}.png"
    fig.savefig(figdir / nome, dpi=300)
    plt.close(fig)
    print(f"[ok] {nome}")


def fig_msweep(df, figdir):
    MS = [1, 2, 4, 8]
    SH = ["abl:MO_MCSHADE_M1", "abl:MO_MCSHADE_M2", "est:MO_MCSHADE", "abl:MO_MCSHADE_M8"]
    fig, axes = plt.subplots(1, 3, figsize=(7.16, 2.4))
    for ax, K in zip(axes, KS):
        H = [serie(df, K, t) for t in SH]
        if any(len(h) == 0 for h in H):
            plt.close(fig)
            print("[fig_msweep] faltam dados")
            return
        med = [np.median(h) for h in H]
        q1 = [np.percentile(h, 25) for h in H]
        q3 = [np.percentile(h, 75) for h in H]
        ax.fill_between(MS, q1, q3, color="#E8730C", alpha=0.18)
        ax.plot(MS, med, "o-", color="#E8730C", ms=4, label="MO-MC-SHADE")
        ax.plot([1, 4], [np.median(serie(df, K, "abl:MO_MCDE_M1")), np.median(serie(df, K, "est:MO_MCDE"))],
                "s--", color="#0B7A6B", ms=4, label="MO-MCDE")
        ax.axhline(np.median(serie(df, K, "abl:GDE3")), color="#9E9E9E", ls=":", lw=1.3, label="GDE3")
        ax.set_xscale("log", base=2)
        ax.set_xticks(MS)
        ax.set_xticklabels(MS)
        ax.set_xlabel("$M$ (children per parent)")
        ax.set_title(f"$K = {K}$", fontsize=9)
        if ax is axes[0]:
            ax.set_ylabel("Median HV (fraction of exact)")
    h, l = axes[0].get_legend_handles_labels()
    fig.legend(h, l, loc="upper center", ncol=3, fontsize=7, frameon=False, bbox_to_anchor=(0.5, 1.0))
    fig.tight_layout(rect=(0, 0, 1, 0.91))
    fig.savefig(figdir / "fig_msweep.png", dpi=300)
    plt.close(fig)
    print("[ok] fig_msweep.png")


def fig_exatas(ex, figdir):
    Ks = [K for K in (13, 5, 2) if K in ex]
    if Ks != [13, 5, 2]:
        print(f"[fig_exact] frentes disponiveis {Ks}; faltam as demais")
    estilo = {13: ("#2c3e50", "-"), 5: ("#E8730C", "-"), 2: ("#2980b9", "-")}
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.16, 2.6))
    for K in Ks:
        P = ex[K]
        S = suportados(P)
        cor, ls = estilo[K]
        for ax in (a1, a2):
            ax.plot(P[:, 0], P[:, 1], ls, color=cor, lw=1.1, label=f"$K={K}$ ({len(P):,} points)", zorder=1)
            ax.scatter(S[:, 0], S[:, 1], s=9, marker="o", facecolor="white", edgecolor=cor, lw=0.8, zorder=2)
    a1.scatter([], [], s=9, marker="o", facecolor="white", edgecolor="k", lw=0.8, label="Supported points")
    a1.set_xscale("log")
    a1.xaxis.set_major_locator(matplotlib.ticker.FixedLocator([700, 1000, 2000, 4000, 7000]))
    a1.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:,.0f}"))
    a1.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    a1.legend(fontsize=6.5, loc="upper right")
    a2.set_xlim(630, 800)
    a2.set_ylim(2.55, 3.3)
    for ax in (a1, a2):
        ax.set_xlabel("Total cost per kg REO" + (", log scale" if ax is a1 else ""))
        ax.set_ylabel(r"GWP (kg CO$_2$-eq per kg REO)")
    fig.tight_layout()
    fig.savefig(figdir / "fig_exact_fronts.png", dpi=300)
    plt.close(fig)
    print("[ok] fig_exact_fronts.png")


def fig_front(ex, df, cks, figdir):
    """Frente exata irrestrita, aproximacoes (execucao de HV mediano) e joelho."""
    fo = ex[13]
    r = Ref(fo)
    fn = r.norm(fo)
    A, B = fn[0], fn[-1]
    AB = B - A
    dist = np.abs(AB[0] * (A[1] - fn[:, 1]) - (A[0] - fn[:, 0]) * AB[1]) / np.linalg.norm(AB)
    knee = fo[int(np.argmax(dist))]
    red = (fo[0, 1] - knee[1]) / fo[0, 1] * 100
    inc = (knee[0] - fo[0, 0]) / fo[0, 0] * 100
    fig, ax = plt.subplots(figsize=(3.5, 2.7))
    fora = int(((fo[:, 0] > 2100) | (fo[:, 1] > 5.0)).sum())
    ax.plot(fo[:, 0], fo[:, 1], "-", color="#2c3e50", lw=1.6, zorder=1,
            label=f"Exact front ({len(fo):,} points" + (f", {fora} beyond the axes)" if fora else ")"))
    for chave, mk, cor, rot in [("est:NSGA2", "o", "#2980b9", "NSGA-II"), ("comp:MOSHADE", "^", "#16a085", "MO-SHADE"),
                                ("est:MO_MCSHADE", "s", "#E8730C", "MO-MC-SHADE")]:
        fonte, cfg = chave.split(":")
        if fonte not in cks:
            continue
        arq = Path(cks[fonte]) / f"ck_K13_{cfg}.mat"
        if not arq.exists():
            continue
        fr, seeds, _, _ = ler_ck(arq)
        hv = serie(df, 13, chave)
        s_med = int(np.argsort(hv)[len(hv) // 2])
        P = nd2(np.unique(fr[s_med], axis=0))
        ax.scatter(P[:, 0], P[:, 1], s=7, marker=mk, alpha=0.55, color=cor, label=rot, zorder=2)
    S = suportados(fo)
    ax.scatter(S[:, 0], S[:, 1], s=40, marker="*", color="#e74c3c", edgecolor="k", lw=0.5,
               label="Supported points", zorder=3)
    ax.scatter([knee[0]], [knee[1]], s=110, marker="D", facecolor="none", edgecolor="#8e44ad", lw=1.4, zorder=4)
    ax.annotate("Knee (%.0f, %.2f)\n$-$%.1f%% GWP for +%.1f%% cost" % (knee[0], knee[1], red, inc),
                xy=(knee[0] + 10, knee[1] + 0.03), xytext=(1050, 3.25), fontsize=7.5, color="#8e44ad",
                arrowprops=dict(arrowstyle="-", color="#8e44ad", lw=1))
    ax.set_xlim(600, 2100)
    ax.set_ylim(2.5, 5.0)
    ax.set_xlabel("Total cost per kg REO")
    ax.set_ylabel(r"GWP (kg CO$_2$-eq per kg REO)")
    ax.legend(fontsize=6.5, loc="upper right")
    fig.tight_layout()
    fig.savefig(figdir / "fig_front.png", dpi=300)
    plt.close(fig)
    print(f"[ok] fig_front.png knee=({knee[0]:.2f}, {knee[1]:.4f}) -{red:.1f}% GWP +{inc:.1f}% custo")


def fig_consolidacao(cons_csv, figdir):
    if not Path(cons_csv).exists():
        print("[fig_consolidation] sem tabela de consolidacao")
        return
    t = pd.read_csv(cons_csv).sort_values("K")
    th = t.dropna(subset=["hv_rel"])
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(3.5, 1.9))
    kk, hh = th.K.values, th.hv_rel.values
    for q in range(len(kk) - 1):
        a1.plot(kk[q:q + 2], hh[q:q + 2], "-" if kk[q + 1] - kk[q] == 1 else ":", color="#2c3e50", lw=1)
    a1.plot(kk, hh, "o", color="#2c3e50", ms=3.5)
    a1.set_ylabel("HV (% of $K=13$)")
    a2.plot(t.K, t.d_custo.values, "o-", color="#2980b9", ms=3.5, label="Min. cost")
    a2.plot(t.K, t.d_gwp.values, "s--", color="#16a085", ms=3.5, label="Min. GWP")
    a2.set_ylabel("Increase (%)")
    a2.legend(fontsize=6.5)
    for a in (a1, a2):
        a.set_xticks([2, 4, 6, 8, 10, 13])
        a.set_xlim(13.6, 1.4)
        a.set_xlabel("$K$")
    fig.tight_layout()
    fig.savefig(figdir / "fig_consolidation.png", dpi=300)
    plt.close(fig)
    print("[ok] fig_consolidation.png")


def fig_speedup(tempodir, figdir):
    # tempo_paralelo_resumo.csv de tempo_r1.py (uma linha por sessao): media geometrica das sessoes,
    # barra do minimo ao maximo; linha pontilhada = escala linear a partir de W = 1
    arq = Path(tempodir) / "tempo_paralelo_resumo.csv"
    if not arq.exists():
        print("[fig_speedup] sem dados")
        return
    t = pd.read_csv(arq)
    taus = sorted(t.tau_ms.unique())
    Ws = sorted(t.W.unique())
    fig, axes = plt.subplots(1, len(taus), figsize=(7.16, 2.3), sharey=False)
    for k, (ax, tau) in enumerate(zip(np.atleast_1d(axes), taus)):
        for M, cor, mk in [(1, "#7f8c8d", "o"), (4, "#E8730C", "s")]:
            s = (t[(t.tau_ms == tau) & (t.M == M)].groupby("W").seg_total
                 .agg(gm=lambda v: float(np.exp(np.log(v).mean())), lo="min", hi="max").reset_index())
            base = s[s.W == 1].gm.values[0]
            ax.errorbar(s.W, s.gm, yerr=[s.gm - s.lo, s.hi - s.gm], fmt=mk + "-", color=cor, ms=3.5,
                        lw=1.0, elinewidth=0.8, capsize=2, label=f"$M={M}$")
            ax.plot(Ws, [base / w for w in Ws], ":", color=cor, lw=0.9,
                    label=f"$M={M}$, linear" if k == 0 else None)
        ax.set_yscale("log")
        ax.yaxis.set_major_locator(mticker.LogLocator(base=10, subs=(1.0, 2.0, 5.0)))
        ax.yaxis.set_major_formatter(mticker.FuncFormatter(lambda v, _: f"{v:g}"))
        ax.yaxis.set_minor_formatter(mticker.NullFormatter())
        ax.set_xlabel("Workers $W$")
        ax.set_title(f"$\\tau = {tau:g}$ ms", fontsize=9)
        ax.set_xticks(Ws)
        if k == 0:
            ax.set_ylabel("Wall-clock time (s)")
    eixos = np.atleast_1d(axes)
    h, l = eixos[0].get_legend_handles_labels()
    eixos[1].legend(h, l, fontsize=6, loc="upper right")
    fig.tight_layout()
    fig.savefig(figdir / "fig_speedup.png", dpi=300)
    plt.close(fig)
    print("[ok] fig_speedup.png")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--metricas", required=True)
    ap.add_argument("--exato", default=str(EXATO_PADRAO))
    ap.add_argument("--figdir", required=True)
    ap.add_argument("--stats", default=None)
    ap.add_argument("--tempo", default=None)
    ap.add_argument("--consolidacao", default=None)
    ap.add_argument("--ck", action="append", default=[])
    a = ap.parse_args()
    figdir = Path(a.figdir)
    figdir.mkdir(parents=True, exist_ok=True)
    df = carregar(a.metricas)
    ex = carregar_exatas(a.exato)
    cks = dict(x.split("=", 1) for x in a.ck)
    fig_front(ex, df, cks, figdir)
    fig_exatas(ex, figdir)
    fig_boxplot(df, figdir)
    fig_boxplot(df, figdir, "IGDp", "fig_boxplot_igdp.png", "IGD$^{+}$ (log scale)")
    fig_msweep(df, figdir)
    if a.stats:
        fig_cd(Path(a.stats), figdir)
        fig_cd(Path(a.stats), figdir, "IGDp")
    if a.consolidacao:
        fig_consolidacao(a.consolidacao, figdir)
    if a.tempo:
        fig_speedup(a.tempo, figdir)


if __name__ == "__main__":
    main()
