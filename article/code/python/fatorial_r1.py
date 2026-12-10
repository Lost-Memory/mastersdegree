"""Analise do fatorial 2 x 3 x 2 com M = 1 (mutacao x controle de F/Cr x correcao de limites).

Le metricas_execucoes.csv (metricas_r1.py). As 12 celulas sao as 10 do grupo fat (Revisao_R1)
mais MO-MCDE M=1 e MO-MC-SHADE M=1 da ablacao original, conferidas bit a bit com as celulas
(rand/1, dither, clip) e (ctpb/1, SHADE, midpoint) do harness novo.

Para cada K e metrica:
  - mediana e IQR de cada celula;
  - efeito principal de cada fator: em cada semente, media das celulas do nivel B menos media
    das celulas do nivel A (as demais combinacoes balanceadas); Wilcoxon pareado sobre as 30
    sementes, Holm entre os contrastes de efeito principal do K; A12 sobre as medias por semente;
  - efeitos simples: cada par de celulas que difere apenas no fator, Wilcoxon pareado, Holm
    dentro do fator e do K.
Uso: python fatorial_r1.py --metricas <csv> --out <pasta>
"""
import argparse
import itertools
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

from estatistica_r1 import MAIOR_MELHOR, a12, holm

NIVEIS = {"mut": ["rand1", "ctpb"], "ctrl": ["fixed", "dither", "shade"], "bnd": ["clip", "mid"]}
ROT = {"rand1": "rand/1", "ctpb": "current-to-pbest/1", "fixed": "fixed", "dither": "dithered",
       "shade": "success-history memory", "clip": "clipping", "mid": "midpoint"}
FATOR = {"mut": "Mutation", "ctrl": "Parameter control", "bnd": "Bound handling"}
ORIG = {("rand1", "dither", "clip"): "abl:MO_MCDE_M1", ("ctpb", "shade", "mid"): "abl:MO_MCSHADE_M1"}


def chave(m, c, b):
    return ORIG.get((m, c, b), f"fat:FAT_{m}_{c}_{b}_M1")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--metricas", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--metrica", action="append", default=None)
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    df = pd.read_csv(a.metricas)
    df["chave"] = df["fonte"] + ":" + df["config"]
    celulas = list(itertools.product(*NIVEIS.values()))
    linhas_cel, linhas_ef, linhas_simples = [], [], []
    for met in a.metrica or ["HV", "IGDp"]:
        mm = MAIOR_MELHOR[met]
        for K in sorted(df.K.unique()):
            sub = df[df.K == K]
            piv = sub.pivot_table(index="seed", columns="chave", values=met, aggfunc="first")
            cols = [chave(*c) for c in celulas]
            if not all(c in piv.columns for c in cols):
                faltam = [c for c in cols if c not in piv.columns]
                print(f"K={K} {met}: faltam {faltam}")
                continue
            P = piv[cols].dropna()
            for c, k in zip(celulas, cols):
                q1, md, q3 = np.percentile(P[k], [25, 50, 75])
                linhas_cel.append(dict(metrica=met, K=K, mut=c[0], ctrl=c[1], bnd=c[2], chave=k,
                                       N=len(P), mediana=md, iqr=q3 - q1))
            ef = []
            for f, niv in NIVEIS.items():
                pos = list(NIVEIS).index(f)
                for A, B in itertools.combinations(niv, 2):
                    ma = P[[chave(*c) for c in celulas if c[pos] == A]].mean(axis=1)
                    mb = P[[chave(*c) for c in celulas if c[pos] == B]].mean(axis=1)
                    d = mb - ma
                    p = 1.0 if np.all(d == 0) else stats.wilcoxon(mb, ma).pvalue
                    ef.append(dict(metrica=met, K=K, fator=FATOR[f], de=ROT[A], para=ROT[B], N=len(P),
                                   delta_mediana=float(np.median(d)), p=p, a12_para=a12(mb, ma, mm)))
                    # efeitos simples
                    simp = []
                    for c in celulas:
                        if c[pos] != A:
                            continue
                        cb = list(c)
                        cb[pos] = B
                        xa, xb = P[chave(*c)], P[chave(*cb)]
                        dd = xb - xa
                        ps = 1.0 if np.all(dd == 0) else stats.wilcoxon(xb, xa).pvalue
                        outros = [ROT[c[j]] for j in range(3) if j != pos]
                        simp.append(dict(metrica=met, K=K, fator=FATOR[f], de=ROT[A], para=ROT[B],
                                         demais=", ".join(outros), mediana_de=float(xa.median()),
                                         mediana_para=float(xb.median()), p=ps, a12_para=a12(xb, xa, mm)))
                    hs = holm([s["p"] for s in simp])
                    for s, h in zip(simp, hs):
                        s["p_holm"] = h
                    linhas_simples += simp
            hp = holm([e["p"] for e in ef])
            for e, h in zip(ef, hp):
                e["p_holm"] = h
            linhas_ef += ef
    pd.DataFrame(linhas_cel).to_csv(out / "fatorial_celulas.csv", index=False)
    pd.DataFrame(linhas_ef).to_csv(out / "fatorial_efeitos_principais.csv", index=False)
    pd.DataFrame(linhas_simples).to_csv(out / "fatorial_efeitos_simples.csv", index=False)
    if linhas_ef:
        print(pd.DataFrame(linhas_ef).to_string())


if __name__ == "__main__":
    main()
