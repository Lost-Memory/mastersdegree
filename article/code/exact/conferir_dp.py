"""Confere as frentes da programacao dinamica (exato_dp.py) com as referencias independentes.

- frentes de referencia (enumeracao para K <= 4, somas de Pareto para K = 13): igualdade de conjuntos
  em aritmetica inteira (custo x 1e6, GWP x 1e9);
- extremos lexicograficos por MILP (extremos_K_v3.csv): custo minimo e GWP minimo de cada K, com o
  segundo objetivo no extremo, devem coincidir com as duas pontas da frente;
- frentes-guia (aproximacoes viaveis): todo ponto-guia deve ser fracamente dominado pela frente.

Uso: python conferir_dp.py --dp out_dp --ref 2=final/out_K2/frente_exata_K2.csv ... --extremos extremos_K_v3.csv
     [--guia 5=guia_K5.csv ...]
"""
import argparse
import csv
import json
import os

import numpy as np


def ler(arq):
    with open(arq, newline='', encoding='utf-8') as fh:
        r = list(csv.DictReader(fh))
    return {(int(round(float(x['custo']) * 1e6)), int(round(float(x['gwp']) * 1e9))) for x in r}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--dp', required=True)
    ap.add_argument('--ref', nargs='*', default=[])
    ap.add_argument('--extremos')
    ap.add_argument('--guia', nargs='*', default=[])
    a = ap.parse_args()
    res, ok = {}, True
    for item in a.ref:
        K, arq = item.split('=', 1)
        arq_dp = os.path.join(a.dp, f'frente_exata_K{K}.csv')
        if not os.path.exists(arq_dp):
            continue
        D, R = ler(arq_dp), ler(arq)
        igual = D == R
        ok &= igual
        res[f'ref_K{K}'] = dict(dp=len(D), ref=len(R), so_dp=len(D - R), so_ref=len(R - D), identicas=igual)
    if a.extremos:
        with open(a.extremos, newline='', encoding='utf-8') as fh:
            for x in csv.DictReader(fh):
                K = int(x['K'])
                arq_dp = os.path.join(a.dp, f'frente_exata_K{K}.csv')
                if not os.path.exists(arq_dp):
                    continue
                D = sorted(ler(arq_dp))
                e1 = (int(round(float(x['custo_min']) * 1e6)), int(round(float(x['gwp_no_custo_min']) * 1e9)))
                e2 = (int(round(float(x['custo_no_gwp_min']) * 1e6)), int(round(float(x['gwp_min']) * 1e9)))
                igual = (D[0] == e1) and (min(D, key=lambda p: (p[1], p[0])) == e2)
                ok &= igual
                res[f'extremos_K{K}'] = dict(dp_custo_min=D[0], milp_custo_min=e1,
                                            dp_gwp_min=min(D, key=lambda p: (p[1], p[0])), milp_gwp_min=e2,
                                            iguais=igual)
    for item in a.guia:
        K, arq = item.split('=', 1)
        arq_dp = os.path.join(a.dp, f'frente_exata_K{K}.csv')
        if not os.path.exists(arq_dp):
            continue
        D = np.array(sorted(ler(arq_dp)), dtype=np.int64)
        Gd = np.array(sorted(ler(arq)), dtype=np.int64)
        k = np.searchsorted(D[:, 0], Gd[:, 0], side='right') - 1
        cob = (k >= 0) & (D[np.maximum(k, 0), 1] <= Gd[:, 1])
        nao = int((~cob).sum())
        ok &= nao == 0
        exatos = len({tuple(p) for p in Gd} & {tuple(p) for p in D})
        res[f'guia_K{K}'] = dict(pontos_guia=len(Gd), nao_dominados_pela_frente=nao, guia_na_frente=exatos)
    print(json.dumps(res, indent=1, default=str))
    print('TUDO CONFERE' if ok else 'DIVERGENCIA')


if __name__ == '__main__':
    main()
