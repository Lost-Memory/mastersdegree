"""n_fornecedores do CSV e o do representante escolhido; compara com o minimo de fornecedores que
atinge o mesmo ponto (forca bruta), em instancias pequenas com empates."""
import csv
import itertools
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import rev_bruto_linha as T  # noqa: E402

OUT = os.path.join(T.BASE, 'out_rev_nforn')


def main():
    rng = np.random.default_rng(11)
    total = excesso = 0
    exemplo = None
    for rep in range(40):
        n, F = 5, 3
        C, G = T.gera(rng, n, F, 3, 'uniforme')
        Kmax = 4
        T.roda_dp(C, G, Kmax, OUT)
        minimo = {}
        for x in itertools.product(range(F), repeat=n):
            v = (int(sum(C[i, x[i]] for i in range(n))), int(sum(G[i, x[i]] for i in range(n))))
            minimo[v] = min(minimo.get(v, 99), len(set(x)))
        for K in range(1, Kmax + 1):
            with open(os.path.join(OUT, f'frente_exata_K{K}.csv'), encoding='utf-8') as fh:
                for r in csv.DictReader(fh):
                    x = [int(r[f'x{i + 1}']) - 1 for i in range(n)]
                    v = (int(sum(C[i, x[i]] for i in range(n))), int(sum(G[i, x[i]] for i in range(n))))
                    total += 1
                    if int(r['n_fornecedores']) > minimo[v]:
                        excesso += 1
                        if exemplo is None:
                            exemplo = (C.tolist(), G.tolist(), K, r, minimo[v])
    print('pontos', total, 'com n_fornecedores acima do minimo', excesso)
    print('exemplo', exemplo)


if __name__ == '__main__':
    main()
