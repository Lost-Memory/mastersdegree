"""Revisao linha a linha de exato_dp.py: compara main() com forca bruta em instancias pequenas.

Confere, para cada K <= Kmax: conjunto de pontos (inteiros) igual ao da forca bruta, coluna
n_fornecedores, rotulos 1..F, e que as strings de custo/gwp do CSV sao exatamente int/1e6 e int/1e9.
"""
import contextlib
import csv
import io
import itertools
import os
import random
import sys
from decimal import Decimal

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))  # folder of exato_dp.py
import exato_dp  # noqa: E402

BASE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(BASE, 'out_rev_linha')


def nd_set(pts):
    pts = set(pts)
    return {p for p in pts if not any(q[0] <= p[0] and q[1] <= p[1] and q != p for q in pts)}


def bruto(C, G, Kmax):
    n, F = C.shape
    by_d = {}
    for x in itertools.product(range(F), repeat=n):
        d = len(set(x))
        c = int(sum(int(C[i, x[i]]) for i in range(n)))
        g = int(sum(int(G[i, x[i]]) for i in range(n)))
        by_d.setdefault(d, set()).add((c, g))
    res = {}
    for K in range(1, Kmax + 1):
        s = set()
        for d, v in by_d.items():
            if d <= K:
                s |= v
        res[K] = nd_set(s)
    return res


def fmt_exato(v, casas):
    q = Decimal(int(v)).scaleb(-casas)
    return f'{q:.{casas}f}'


def roda_dp(C, G, Kmax, out=OUT):
    exato_dp.carregar = lambda: (C.copy(), G.copy())
    sys.argv = ['x', '--Kmax', str(Kmax), '--out', out]
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        exato_dp.main()
    n, F = C.shape
    res = {}
    for K in range(1, Kmax + 1):
        with open(os.path.join(out, f'frente_exata_K{K}.csv'), encoding='utf-8') as fh:
            rows = list(csv.reader(fh))
        assert rows[0][:3] == ['custo', 'gwp', 'n_fornecedores'] and len(rows[0]) == 3 + n
        pts = []
        for r in rows[1:]:
            x = [int(v) - 1 for v in r[3:]]
            assert all(0 <= j < F for j in x), ('rotulo fora', r)
            assert int(r[2]) == len(set(x)) <= K, ('n_fornecedores', r)
            c = int(sum(int(C[i, x[i]]) for i in range(n)))
            g = int(sum(int(G[i, x[i]]) for i in range(n)))
            assert r[0] == fmt_exato(c, 6), ('custo formatado', r[0], c)
            assert r[1] == fmt_exato(g, 9), ('gwp formatado', r[1], g)
            pts.append((c, g))
        assert len(pts) == len(set(pts)), 'pontos repetidos'
        res[K] = set(pts)
    return res


def gera(rng, n, F, vmax, modo):
    if modo == 'uniforme':
        C = rng.integers(0, vmax + 1, (n, F))
        G = rng.integers(0, vmax + 1, (n, F))
    elif modo == 'anticorrelado':
        C = rng.integers(0, vmax + 1, (n, F))
        G = vmax - C + rng.integers(0, 2, (n, F))
    elif modo == 'constante':
        C = np.full((n, F), rng.integers(0, 3))
        G = np.full((n, F), rng.integers(0, 3))
    elif modo == 'escala_real':
        C = rng.integers(0, 15_154_736_566 + 1, (n, F))
        G = rng.integers(0, 14_036_538_673 + 1, (n, F))
    else:
        raise ValueError(modo)
    return C.astype(np.int64), G.astype(np.int64)


def main():
    rng = np.random.default_rng(20261208)
    random.seed(1)
    casos = 0
    falhas = []
    combos = [(1, 1), (1, 3), (2, 1), (2, 2), (3, 3), (4, 2), (4, 4), (5, 3), (5, 4), (6, 3), (6, 4), (7, 3)]
    for rep in range(12):
        for (n, F) in combos:
            for modo, vmax in (('uniforme', 3), ('uniforme', 20), ('anticorrelado', 6), ('constante', 0),
                               ('escala_real', 0)):
                if modo == 'escala_real' and rep > 3:
                    continue
                C, G = gera(rng, n, F, vmax, modo)
                Kmax = int(rng.integers(1, n + 3))
                try:
                    got = roda_dp(C, G, Kmax)
                except Exception as e:  # noqa: BLE001
                    falhas.append(('excecao', n, F, modo, Kmax, repr(e), C.tolist(), G.tolist()))
                    continue
                ref = bruto(C, G, Kmax)
                for K in range(1, Kmax + 1):
                    if got[K] != ref[K]:
                        falhas.append(('divergencia', n, F, modo, Kmax, K, sorted(got[K] - ref[K]),
                                       sorted(ref[K] - got[K]), C.tolist(), G.tolist()))
                casos += 1
    print('casos', casos, 'falhas', len(falhas))
    for f in falhas[:5]:
        print(f)


if __name__ == '__main__':
    main()
