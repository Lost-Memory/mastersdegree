"""Metricas da revisao R1 contra as frentes EXATAS de cada K.

Para cada checkpoint ck_K{K}_{config}.mat (validacao, ablacao e grupos novos)
calcula, execucao a execucao:
  HV (fracao do HV exato do proprio K; normalizacao pela faixa da frente exata
  do K; ponto de referencia (1,1; 1,1)), IGD, IGD+, GD, pureza (fracao dos
  pontos da aproximacao que estao na frente exata), cobertura (fracao da frente
  exata encontrada), N.

Uso:
  python metricas_r1.py [--exato <pasta das frentes exatas>] \
      --fonte nome=pasta [--fonte ...] --out <pasta de saida>
  --exato accepts the package layout (<folder>/frente_exata_K{K}.csv; default
  article/exact/fronts) or the original one (<folder>/out_K{K}/frente_exata_K{K}.csv); the front
  of K = 1 is ignored.
  Custos.csv and GWP.csv are read from <repository root>/data.
Nao altera nada nas pastas de entrada.
"""
import argparse
import csv
import json
import re
from pathlib import Path

import numpy as np
import scipy.io as sio

REF = 1.1
RAIZ = Path(__file__).resolve().parents[3]  # repository root
DADOS = RAIZ / "data"
EXATO_PADRAO = RAIZ / "article" / "exact" / "fronts"


def ler_matriz(arq):
    with open(arq, newline="", encoding="utf-8-sig") as fh:
        linhas = list(csv.reader(fh))
    return np.array([[float(v.replace(",", ".")) for v in r[1:]] for r in linhas[1:] if r and r[0].strip()])


def nd2(P):
    """Filtro de nao dominancia 2D (remove dominados e duplicatas)."""
    if len(P) == 0:
        return P.reshape(0, 2)
    P = P[np.lexsort((P[:, 1], P[:, 0]))]
    keep = []
    best = np.inf
    for k, (_, g) in enumerate(P):
        if g < best - 1e-12:
            keep.append(k)
            best = g
    return P[keep]


def frente_irrestrita():
    C = ler_matriz(DADOS / "Custos.csv")
    G = ler_matriz(DADOS / "GWP.csv")
    F = np.zeros((1, 2))
    for i in range(C.shape[0]):
        loc = nd2(np.c_[C[i], G[i]])
        F = nd2((F[:, None, :] + loc[None, :, :]).reshape(-1, 2))
    return F


def arquivos_exatos(pasta):
    """Exact-front files in <pasta>/frente_exata_K{K}.csv (package layout) or in
    <pasta>/out_K{K}/frente_exata_K{K}.csv (original layout), in sorted order; K = 1 is ignored."""
    p = Path(pasta)
    arqs = sorted(p.glob("frente_exata_K*.csv")) or sorted(p.glob("out_K*/frente_exata_K*.csv"))
    return [a for a in arqs if int(re.search(r"K(\d+)$", a.stem).group(1)) > 1]


def carregar_exatas(pasta):
    ex = {13: frente_irrestrita()}
    for arq in arquivos_exatos(pasta):
        K = int(re.search(r"K(\d+)", arq.stem).group(1))
        with open(arq, newline="") as fh:
            r = list(csv.DictReader(fh))
        P = nd2(np.array([[float(x["custo"]), float(x["gwp"])] for x in r]))
        if K == 13:
            # validacao: o eps-restricao em K=13 deve reproduzir a soma de Pareto
            A = ex[13]
            same = len(A) == len(P) and np.allclose(A, P, rtol=0, atol=1e-6)
            print(f"[conferencia] K=13 DP {len(P)} pts x somas de Pareto {len(A)} pts: "
                  f"{'IDENTICAS' if same else 'DIFERENTES'}")
            continue
        ex[K] = P
    return ex


class Ref:
    def __init__(self, P):
        self.P = P
        self.lo = P.min(0)
        self.rg = P.max(0) - self.lo
        self.Z = self.norm(P)
        self.hv = hv2(self.Z)

    def norm(self, A):
        return (A - self.lo) / self.rg


def hv2(Z):
    Z = Z[(Z[:, 0] < REF) & (Z[:, 1] < REF)]
    Z = nd2(Z)
    if len(Z) == 0:
        return 0.0
    y = np.r_[REF, Z[:-1, 1]]
    return float(np.sum((REF - Z[:, 0]) * (y - Z[:, 1])))


def metricas(A, ref):
    A = np.asarray(A, dtype=float).reshape(-1, 2)
    A = A[np.all(np.isfinite(A), 1)]
    if len(A) == 0:
        return dict(N=0, HV=0.0, IGD=np.nan, IGDp=np.nan, GD=np.nan, pureza=0.0, cobertura=0.0)
    U = nd2(np.unique(A, axis=0))  # o conjunto devolvido e o nao dominado da saida
    Za = ref.norm(U)
    Zp = ref.Z
    D = np.sqrt(((Zp[:, None, :] - Za[None, :, :]) ** 2).sum(-1))  # |P*| x |A|
    igd = float(D.min(1).mean())
    gd = float(D.min(0).mean())
    Dp = np.sqrt((np.maximum(Za[None, :, :] - Zp[:, None, :], 0) ** 2).sum(-1))
    igdp = float(Dp.min(1).mean())
    na_frente = D.min(0) < 1e-9
    achados = D.min(1) < 1e-9
    nd = nd2(U)
    return dict(N=len(nd), HV=hv2(ref.norm(nd)) / ref.hv, IGD=igd, IGDp=igdp, GD=gd,
                pureza=float(na_frente.mean()), cobertura=float(achados.mean()))


def ler_ck(arq):
    m = sio.loadmat(arq, squeeze_me=False)
    fr = [np.asarray(f, dtype=float).reshape(-1, 2) if np.size(f) else np.zeros((0, 2))
          for f in m["fronts"].ravel()]
    if "seeds" in m:
        seeds = m["seeds"].ravel().astype(int)
    else:
        seeds = np.arange(1, len(fr) + 1)
    tempos = m["tempos"].ravel() if "tempos" in m else np.full(len(fr), np.nan)
    nfe = m["nfe"].ravel() if "nfe" in m else np.full(len(fr), np.nan)
    return fr, seeds, tempos, nfe


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--exato", default=str(EXATO_PADRAO))
    ap.add_argument("--fonte", action="append", required=True, help="nome=pasta com ck_K*_*.mat")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    ex = carregar_exatas(a.exato)
    refs = {K: Ref(P) for K, P in ex.items()}
    resumo_ref = {K: dict(pontos=len(r.P), custo=[float(r.P[:, 0].min()), float(r.P[:, 0].max())],
                          gwp=[float(r.P[:, 1].min()), float(r.P[:, 1].max())], hv_norm=r.hv)
                  for K, r in refs.items()}
    (out / "frentes_exatas_resumo.json").write_text(json.dumps(resumo_ref, indent=2), encoding="utf-8")
    for K, r in sorted(refs.items()):
        print(f"K={K:2d}: {len(r.P)} pontos exatos, HV normalizado {r.hv:.6f}")
    linhas = []
    for f in a.fonte:
        nome, pasta = f.split("=", 1)
        for arq in sorted(Path(pasta).glob("ck_K*_*.mat")):
            mK = re.match(r"ck_K(\d+)_(.+)$", arq.stem)
            K, cfg = int(mK.group(1)), mK.group(2)
            if K not in refs:
                print(f"[sem frente exata] {arq.name}")
                continue
            fr, seeds, tempos, nfe = ler_ck(arq)
            for A, s, t, n in zip(fr, seeds, tempos, nfe):
                m = metricas(A, refs[K])
                linhas.append(dict(fonte=nome, config=cfg, K=K, seed=int(s), tempo_s=float(t),
                                   nfe=float(n), **m))
            print(f"{nome:10s} K={K:2d} {cfg:28s} {len(fr)} execucoes, HV mediano "
                  f"{np.median([l['HV'] for l in linhas[-len(fr):]]):.4f}")
    campos = list(linhas[0].keys())
    with open(out / "metricas_execucoes.csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=campos)
        w.writeheader()
        w.writerows(linhas)
    print(f"{len(linhas)} linhas em {out / 'metricas_execucoes.csv'}")


if __name__ == "__main__":
    main()
