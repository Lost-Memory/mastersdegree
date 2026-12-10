"""Consolidacao de fornecedores (revisao R1): extremos exatos por K e HV das frentes exatas.

Le os extremos lexicograficos de cada K (extremos_K_v3.csv, MILP exato) e as frentes exatas
disponiveis (exato/final/out_K{K}/frente_exata_K{K}.csv). Para cada K grava:
  custo_min, gwp_min        extremos exatos
  d_custo, d_gwp            aumento percentual sobre K = 13
  hv_rel                    HV da frente exata de K na normalizacao de K = 13, em % de HV(P*_13)
                            (vazio quando a frente exata de K nao foi calculada)
  pontos, suportados        tamanho da frente exata e numero de pontos suportados
  joelho_custo, joelho_gwp  ponto de maior distancia a corda entre os extremos (normalizacao de K)
  joelho_red_gwp, joelho_inc_custo  reducao do GWP e aumento do custo do joelho em relacao ao
                            extremo de custo minimo, em %

Uso: python consolidacao_r1.py --extremos ../../exact/verification/extremos_K_v3.csv \
         --exato ../../exact/fronts --out pasta
  --exato accepts the package layout (<folder>/frente_exata_K{K}.csv; default
  article/exact/fronts) or the original one (<folder>/out_K{K}/frente_exata_K{K}.csv); the front
  of K = 1 is ignored.
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

EXATO_PADRAO = Path(__file__).resolve().parents[3] / "article" / "exact" / "fronts"  # package default


def ler_frente(arq):
    P = pd.read_csv(arq).iloc[:, :2].to_numpy(float)
    return P[np.lexsort((P[:, 1], P[:, 0]))]


def hv2(P, ref):
    """Hipervolume 2D de pontos nao dominados ordenados por f1 crescente (minimizacao)."""
    P = P[(P[:, 0] <= ref[0]) & (P[:, 1] <= ref[1])]
    P = P[np.argsort(P[:, 0])]
    h, g_ant = 0.0, ref[1]
    for f1, f2 in P:
        if f2 < g_ant:
            h += (ref[0] - f1) * (g_ant - f2)
            g_ant = f2
    return h


def suportados(P):
    """Pontos na envoltoria convexa inferior (pontos suportados) de uma frente ordenada por f1."""
    h = []
    for p in P:
        while len(h) >= 2:
            a, b = h[-2], h[-1]
            cr = (b[0] - a[0]) * (p[1] - a[1]) - (b[1] - a[1]) * (p[0] - a[0])
            if cr <= 0:
                h.pop()
            else:
                break
        h.append(p)
    return np.array(h)


def joelho(P):
    lo, hi = P.min(0), P.max(0)
    fn = (P - lo) / (hi - lo)
    A, B = fn[0], fn[-1]
    AB = B - A
    d = np.abs(AB[0] * (A[1] - fn[:, 1]) - (A[0] - fn[:, 0]) * AB[1]) / np.hypot(*AB)
    return P[int(np.argmax(d))]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--extremos", required=True)
    ap.add_argument("--exato", default=str(EXATO_PADRAO))
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    ext = pd.read_csv(a.extremos).set_index("K")
    fr = {}
    planos = list(Path(a.exato).glob("frente_exata_K*.csv"))
    if planos:  # package layout: <exato>/frente_exata_K{K}.csv
        pares = [(int(f.stem.split("_K")[1]), f) for f in planos]
    else:  # original layout: <exato>/out_K{K}/frente_exata_K{K}.csv
        pares = [(int(d.name[5:]), d / f"frente_exata_K{d.name[5:]}.csv") for d in Path(a.exato).glob("out_K*")]
    for K, arq in pares:
        if K > 1 and arq.exists():
            fr[K] = ler_frente(arq)
    P13 = fr[13]
    lo, hi = P13.min(0), P13.max(0)
    ref = np.array([1.1, 1.1])
    hv13 = hv2((P13 - lo) / (hi - lo), ref)
    c13, g13 = ext.loc[13, "custo_min"], ext.loc[13, "gwp_min"]
    linhas = []
    for K in sorted(ext.index):
        l = dict(K=K, custo_min=ext.loc[K, "custo_min"], gwp_min=ext.loc[K, "gwp_min"],
                 d_custo=100 * (ext.loc[K, "custo_min"] / c13 - 1), d_gwp=100 * (ext.loc[K, "gwp_min"] / g13 - 1))
        if K in fr:
            P = fr[K]
            kn = joelho(P)
            l.update(hv_rel=100 * hv2((P - lo) / (hi - lo), ref) / hv13, pontos=len(P), suportados=len(suportados(P)),
                     joelho_custo=kn[0], joelho_gwp=kn[1],
                     joelho_red_gwp=100 * (P[0, 1] - kn[1]) / P[0, 1], joelho_inc_custo=100 * (kn[0] - P[0, 0]) / P[0, 0])
            assert abs(P[0, 0] - l["custo_min"]) < 1e-5 and abs(P[:, 1].min() - l["gwp_min"]) < 1e-8, K
        linhas.append(l)
    t = pd.DataFrame(linhas)
    t.to_csv(out / "consolidacao.csv", index=False)
    print(t.to_string(index=False, float_format=lambda x: f"{x:.4f}"))


if __name__ == "__main__":
    main()
