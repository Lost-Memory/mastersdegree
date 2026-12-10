"""Extremos exatos da frente com consolidacao para cada K: ponto de custo minimo
(lexicografico: min f1, depois min f2) e ponto de GWP minimo (min f2, depois min f1).
Mesmo modelo, escalas e tolerancias de exato_eps2.py. Uso: python extremos_K.py --out extremos_K.csv
"""
import argparse, csv, time
from multiprocessing import Pool

import numpy as np

from exato_eps2 import Modelo, TOL_F1


def extremos(K):
    t0 = time.time()
    M = Modelo(K)
    pc, _ = M.lexico(-np.inf, np.inf)                      # custo minimo
    r = M.resolver(M.gvec, -np.inf, np.inf)                # GWP minimo
    _, _, f2i = M.decodificar(r.x)
    r2 = M.resolver(M.cvec, -np.inf, f2i / 1e9 + 5e-10)    # menor custo com esse GWP
    esc, f1i, f2i2 = M.decodificar(r2.x if r2.status == 0 else r.x)
    return dict(K=K, custo_min=pc['f1i'] / 1e6, gwp_no_custo_min=pc['f2i'] / 1e9,
                gwp_min=f2i2 / 1e9, custo_no_gwp_min=f1i / 1e6, lex_ok=pc['lex_ok'] and r2.status == 0,
                seg=time.time() - t0)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--out', required=True)
    ap.add_argument('--workers', type=int, default=3)
    a = ap.parse_args()
    with Pool(a.workers) as pool:
        res = sorted(pool.map(extremos, list(range(2, 14))), key=lambda d: d['K'])
    with open(a.out, 'w', newline='', encoding='utf-8') as fh:
        w = csv.DictWriter(fh, fieldnames=list(res[0].keys()))
        w.writeheader()
        w.writerows(res)
    for d in res:
        print(d, flush=True)


if __name__ == '__main__':
    main()
