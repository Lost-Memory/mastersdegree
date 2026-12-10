"""Tabela de tempos (revisao R1).

Entradas
  --aval      tempo_avaliacao.csv de Tempo_R1.m (parte A: custo de uma avaliacao por K)
  --paralelo  tempo_paralelo.csv de Tempo_R1.m (parte C: mestre-escravo do MO-MC-SHADE)
  --ck        pasta com ck_K{K}_{config}.mat do grupo 'tempo' (11 algoritmos, sementes 1 a 5)
Saidas (em --out)
  tempo_avaliacao_resumo.csv, tempo_algoritmos.csv, tempo_paralelo_resumo.csv, tab_timing.tex

Uso: python tempo_r1.py --aval A.csv --paralelo C.csv --ck pasta --out pasta
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.io as sio

ROTULOS = [("FAT_ctpb_shade_mid_M4", "MO-MC-SHADE"), ("FAT_rand1_dither_clip_M4", "MO-MCDE"),
           ("FAT_rand1_fixed_clip_M1", "GDE3"), ("MOSHADE", "MO-SHADE"), ("MOSADE", "MOSaDE"),
           ("MOEADDE", "MOEA/D-DE"), ("MOEAD_AV", "MOEA/D"), ("NSGA2", "NSGA-II"), ("SPEA2", "SPEA2"),
           ("SMSEMOA", "SMS-EMOA"), ("MOPSO_C", "MOPSO")]
KS = [2, 5, 13]


def fmt_s(x):
    return "--" if not np.isfinite(x) else f"{x:,.0f}"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--aval", required=True, nargs="+", help="um tempo_avaliacao.csv por sessao")
    ap.add_argument("--paralelo", required=True, nargs="+", help="um tempo_paralelo.csv por sessao")
    ap.add_argument("--ck", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)

    # A: custo de uma avaliacao. Minimo das repeticoes de todas as sessoes: no processador hibrido
    # (nucleos de desempenho e de eficiencia), a mediana mistura os dois tipos de nucleo.
    ta = pd.concat([pd.read_csv(f).assign(sessao=i + 1) for i, f in enumerate(a.aval)], ignore_index=True)
    ra = ta.groupby("K").agg(us=("us_por_aval", "min"), us_rep=("us_reparo_por_aval", "min"),
                             frac=("frac_reparadas", "median"), n_rep=("us_por_aval", "size"),
                             us_max=("us_por_aval", "max")).reset_index().sort_values("K")
    ra["frac_reparo"] = ra.us_rep / ra.us
    ra["us_por_remocao"] = ra.us_rep / (13 - ra.K).where(ra.K < 13)
    ra.to_csv(out / "tempo_avaliacao_resumo.csv", index=False)

    # B: tempo de parede das execucoes completas (mediana das sementes)
    lin = []
    for cfg, rot in ROTULOS:
        for K in KS:
            arq = Path(a.ck) / f"ck_K{K}_{cfg}.mat"
            if not arq.exists():
                lin.append(dict(config=cfg, rotulo=rot, K=K, n=0, mediana_s=np.nan, min_s=np.nan, max_s=np.nan))
                continue
            m = sio.loadmat(arq, squeeze_me=True)
            t = np.atleast_1d(np.asarray(m["tempos"], float))
            s = np.atleast_1d(np.asarray(m["seeds"], int))
            t = t[(s >= 1) & (s <= 5)]
            if len(t) != 5 or not (t > 0).all():
                raise SystemExit(f"{arq.name}: esperadas as sementes 1 a 5 com tempo positivo")
            lin.append(dict(config=cfg, rotulo=rot, K=K, n=len(t), mediana_s=float(np.median(t)),
                            min_s=float(t.min()), max_s=float(t.max())))
    tb = pd.DataFrame(lin)
    tb.to_csv(out / "tempo_algoritmos.csv", index=False)

    # C: mestre-escravo; aceleracao sobre W = 1 e fracao do tempo nas avaliacoes
    # (uma linha por sessao; a aceleracao usa o W = 1 da mesma sessao)
    partes = []
    for i, f in enumerate(a.paralelo):
        tc = pd.read_csv(f).assign(sessao=i + 1)
        base = tc[tc.W == 1].set_index(["tau_ms", "M"]).seg_total
        tc["speedup"] = [base[(r.tau_ms, r.M)] / r.seg_total for r in tc.itertuples()]
        tc["frac_aval"] = tc.seg_avaliar / tc.seg_total
        partes.append(tc)
    tc = pd.concat(partes, ignore_index=True)
    tc.to_csv(out / "tempo_paralelo_resumo.csv", index=False)
    # mais rapida com M = 4 sobre a mais rapida com M = 1, por sessao e tau
    rz = (tc.groupby(["sessao", "tau_ms", "M"]).seg_total.min().unstack("M")
          .assign(razao_M4_M1=lambda d: d[4] / d[1]).reset_index())
    rz.to_csv(out / "tempo_paralelo_razao_M.csv", index=False)

    # tabela LaTeX (duas partes)
    L = ["\\begin{table}[!t]", "\\centering",
         "\\caption{\\textbf{Running time: cost of one evaluation and wall-clock time of complete runs}}",
         "\\label{tab:timing}", "\\footnotesize", "\\setlength{\\tabcolsep}{4pt}",
         "\\begin{tabular}{lrrr}", "\\toprule",
         "\\multicolumn{4}{l}{(a) One evaluation, single thread}\\\\", "\\midrule",
         "$K$ & Evaluation ($\\mu$s) & Repair ($\\mu$s) & Repaired (\\%)\\\\", "\\midrule"]
    for r in ra.itertuples():
        rep = "--" if r.K == 13 else f"{r.us_rep:.2f}"
        fr = "--" if r.K == 13 else f"{100 * r.frac:.2f}"
        L.append(f"{r.K} & {r.us:.2f} & {rep} & {fr}\\\\")
    L += ["\\midrule", "\\multicolumn{4}{l}{(b) Complete run, $10^{6}$ evaluations (s)}\\\\", "\\midrule",
          "Algorithm & $K = 2$ & $K = 5$ & $K = 13$\\\\", "\\midrule"]
    for cfg, rot in ROTULOS:
        s = tb[tb.config == cfg].set_index("K").mediana_s
        L.append(rot + " & " + " & ".join(fmt_s(s.get(K, np.nan)) for K in KS) + "\\\\")
    L += ["\\bottomrule", "\\end{tabular}", "\\\\[2pt]",
          "\\parbox{\\columnwidth}{\\footnotesize (a) Minimum of six repetitions, in two sessions, over the "
          "same $2 \\times 10^{5}$ random vectors; repair time measured separately on the rounded vectors. "
          "(b) Median wall-clock time of seeds 1 to 5, with five runs executed concurrently, one per worker, "
          "and the diagnostic counters of the quality experiments disabled.}",
          "\\end{table}"]
    (out / "tab_timing.tex").write_text("\n".join(L) + "\n", encoding="utf-8")
    print(ra.to_string(index=False))
    print(tb.pivot(index="rotulo", columns="K", values="mediana_s").to_string())
    print(tc[["sessao", "tau_ms", "M", "W", "seg_total", "speedup", "frac_aval"]].to_string(index=False))
    print(rz.to_string(index=False))


if __name__ == "__main__":
    main()
