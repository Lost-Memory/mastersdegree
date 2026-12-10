"""Cobertura da frente exata por regiao (revisao R1, vies do reparo).

Divide a frente exata de cada K em tres tercos pela posicao normalizada do custo
(0 = custo minimo, 1 = custo maximo): extremo de custo baixo [0, 1/3), meio
[1/3, 2/3) e extremo de GWP baixo [2/3, 1]. Para cada execucao grava a fracao dos
pontos exatos de cada terco encontrada pela aproximacao (cobertura por regiao) e
a menor distancia normalizada da aproximacao a cada extremo da frente (custo
minimo e GWP minimo).

Uso: python regioes_r1.py --exato ../../exact/fronts --fonte nome=pasta [--fonte ...]
         [--configs A,B,...] --out pasta
Nao altera nada nas pastas de entrada.
"""
import argparse
import csv
import re
from pathlib import Path

import numpy as np

from metricas_r1 import Ref, carregar_exatas, ler_ck, nd2


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--exato", required=True)
    ap.add_argument("--fonte", action="append", required=True)
    ap.add_argument("--configs", default="")
    ap.add_argument("--Ks", default="2,5")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    so = set(c for c in a.configs.split(",") if c)
    Ks = set(int(k) for k in a.Ks.split(","))
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    ex = carregar_exatas(a.exato)
    refs = {K: Ref(P) for K, P in ex.items() if K in Ks}
    linhas = []
    for f in a.fonte:
        nome, pasta = f.split("=", 1)
        for arq in sorted(Path(pasta).glob("ck_K*_*.mat")):
            mK = re.match(r"ck_K(\d+)_(.+)$", arq.stem)
            K, cfg = int(mK.group(1)), mK.group(2)
            if K not in refs or (so and cfg not in so):
                continue
            ref = refs[K]
            pos = ref.Z[:, 0]  # custo normalizado de cada ponto exato
            terco = np.minimum((pos * 3).astype(int), 2)
            ext_c = ref.Z[np.argmin(ref.Z[:, 0])]
            ext_g = ref.Z[np.argmin(ref.Z[:, 1])]
            fr, seeds, _, _ = ler_ck(arq)
            for A, s in zip(fr, seeds):
                A = np.asarray(A, float).reshape(-1, 2)
                A = A[np.all(np.isfinite(A), 1)]
                Za = ref.norm(nd2(np.unique(A, axis=0))) if len(A) else np.zeros((0, 2))
                if len(Za):
                    D = np.sqrt(((ref.Z[:, None, :] - Za[None, :, :]) ** 2).sum(-1))
                    ach = D.min(1) < 1e-9
                    dc = float(np.sqrt(((Za - ext_c) ** 2).sum(1)).min())
                    dg = float(np.sqrt(((Za - ext_g) ** 2).sum(1)).min())
                else:
                    ach = np.zeros(len(ref.Z), bool)
                    dc = dg = np.nan
                linhas.append(dict(fonte=nome, config=cfg, K=K, seed=int(s),
                                   cob_custo=float(ach[terco == 0].mean()),
                                   cob_meio=float(ach[terco == 1].mean()),
                                   cob_gwp=float(ach[terco == 2].mean()),
                                   dist_ext_custo=dc, dist_ext_gwp=dg))
            print(f"{nome:6s} K={K:2d} {cfg:28s} {len(fr)} execucoes", flush=True)
    with open(out / "regioes_execucoes.csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(linhas[0].keys()))
        w.writeheader()
        w.writerows(linhas)
    for K, r in sorted(refs.items()):
        t = np.minimum((r.Z[:, 0] * 3).astype(int), 2)
        print(f"K={K}: pontos exatos por terco (custo, meio, GWP) = {[int((t == i).sum()) for i in range(3)]}")


if __name__ == "__main__":
    main()
