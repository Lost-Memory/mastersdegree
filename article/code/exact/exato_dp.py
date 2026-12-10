"""Frentes exatas do regime de consolidacao por programacao dinamica sobre particoes dos insumos.

Toda solucao com no maximo K fornecedores distintos induz uma particao dos n insumos em no maximo K
blocos (os insumos atendidos por um mesmo fornecedor), e toda atribuicao de um fornecedor a cada bloco
de uma particao com no maximo K blocos e viavel. Logo, para U subconjunto dos insumos e k >= 1,

    F_1(U) = ND{ (c_j(U), g_j(U)) : j = 1..F },   c_j(U) = sum_{i in U} c_ij,
    F_k(U) = ND( union_{A subset U, min(U) in A}  F_1(A) (+) F_{k-1}(U minus A) ),  F_{k-1}(vazio) = {(0,0)},

em que (+) e a soma de Minkowski e ND o filtro de nao dominancia; F_k(insumos) e a frente exata com
K = k. A ancora min(U) in A evita gerar a mesma particao em ordens diferentes. A restricao de uma
solucao eficiente a U minus A e eficiente no subproblema (aditividade), e o bloco A usa um fornecedor
nao dominado em A; portanto o filtro ND nas etapas intermediarias nao perde pontos da frente.

Poda (segura): um parcial q sobre U e descartado se q + ideal(complemento de U) for estritamente
dominado (<= nas duas, diferente) por um ponto de F_{k-1}(insumos), que e viavel para todo K >= k-1.
Toda solucao que completa q fica entao estritamente dominada por uma solucao viavel. Como os limites
usados ate o nivel k sao viaveis para K = k, cada F_k(insumos) e exato para K = k.

Aritmetica inteira exata (custo x 1e6, GWP x 1e9). Cada ponto final e reconstruido como atribuicao, e
seus objetivos e o numero de fornecedores distintos sao recalculados a partir dos dados.

Uso: python exato_dp.py --Kmax 5 --out out_dp
Package: Custos.csv and GWP.csv are read from the folder of this script or, if absent there, from
<repository root>/data. Relative --out paths are taken relative to the folder of this script.
"""
import argparse
import csv
import json
import os
import time

import numpy as np

AQUI = os.path.dirname(os.path.abspath(__file__))


def _arq_dados(nome):
    """Custos.csv / GWP.csv: first the folder of this script, then <repository root>/data."""
    from pathlib import Path
    p = Path(AQUI) / nome
    return str(p) if p.is_file() else str(Path(__file__).resolve().parents[3] / 'data' / nome)


def carregar():
    def ler(nome, esc):
        with open(_arq_dados(nome), encoding='utf-8') as fh:
            rows = list(csv.reader(fh))
        return np.array([[int(round(float(v) * esc)) for v in r[1:]] for r in rows[1:]], dtype=np.int64)
    return ler('Custos.csv', 10**6), ler('GWP.csv', 10**9)


def nd(c, g):
    """Indices do conjunto nao dominado (sem repeticoes), ordenado por c crescente."""
    if len(c) == 0:
        return np.zeros(0, np.int64)
    o = np.lexsort((g, c))
    g2 = g[o]
    pm = np.minimum.accumulate(g2)
    keep = np.empty(len(o), bool)
    keep[0] = True
    keep[1:] = g2[1:] < pm[:-1]
    return o[keep]


def estrit_dominado(ubc, ubg, bc, bg):
    """True onde algum ponto do conjunto ND (ubc crescente) e <= (bc, bg) e diferente dele."""
    out = np.zeros(len(bc), bool)
    if len(ubc) == 0 or len(bc) == 0:
        return out
    k = np.searchsorted(ubc, bc, side='right') - 1
    ok = k >= 0
    kk = k[ok]
    u1, u2 = ubc[kk], ubg[kk]
    b1, b2 = bc[ok], bg[ok]
    out[ok] = (u2 < b2) | ((u2 == b2) & (u1 < b1))
    return out


class Frente:
    __slots__ = ('c', 'g', 'A', 'j', 'prev', 'lev')

    def __init__(self, c, g, A, j, prev, lev):
        self.c, self.g, self.A, self.j, self.prev, self.lev = c, g, A, j, prev, lev


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--Kmax', type=int, required=True)
    ap.add_argument('--out', required=True)
    a = ap.parse_args()
    out = os.path.join(AQUI, a.out) if not os.path.isabs(a.out) else a.out
    os.makedirs(out, exist_ok=True)
    t0 = time.time()
    C, G = carregar()
    n, F = C.shape
    NS, FULL = 1 << n, (1 << n) - 1
    pop = np.array([bin(u).count('1') for u in range(NS)])

    # somas por subconjunto de insumos (NS x F) e ideal do complemento
    CA = np.zeros((NS, F), np.int64)
    GA = np.zeros((NS, F), np.int64)
    ic, ig = C.min(1), G.min(1)
    IC = np.zeros(NS, np.int64)
    IG = np.zeros(NS, np.int64)
    for U in range(1, NS):
        low = U & -U
        i = low.bit_length() - 1
        CA[U] = CA[U ^ low] + C[i]
        GA[U] = GA[U ^ low] + G[i]
        IC[U] = IC[U ^ low] + ic[i]
        IG[U] = IG[U ^ low] + ig[i]
    ICc = IC[FULL ^ np.arange(NS)]
    IGc = IG[FULL ^ np.arange(NS)]

    # nivel 1: um fornecedor por subconjunto
    P1 = [None] * NS
    niv = {1: {}}
    for U in range(1, NS):
        idx = nd(CA[U], GA[U])
        P1[U] = (CA[U][idx], GA[U][idx], idx.astype(np.int64))
        niv[1][U] = Frente(P1[U][0], P1[U][1], np.full(len(idx), U, np.int64), P1[U][2],
                           np.full(len(idx), -1, np.int64), 1)
    tam_p1 = [len(P1[U][0]) for U in range(1, NS)]
    print(f'nivel 1: |F_1| medio {np.mean(tam_p1):.1f}, max {max(tam_p1)}; F_1(todos) = {len(P1[FULL][0])} pts '
          f'[{time.time() - t0:.1f}s]', flush=True)
    resumo = {'n': n, 'F': F, 'niveis': []}

    def calcula(k, U, UB):
        m = U & -U
        R = U ^ m
        cs, gs, As, js, ps = [], [], [], [], []
        sub = R
        while True:
            A = m | sub
            V = U ^ A
            pc, pg, pj = P1[A]
            if V == 0:
                qc, qg = pc, pg
                jj = pj
                pv = np.full(len(pc), -1, np.int64)
            else:
                fv = niv[k - 1][V]
                nv = len(fv.c)
                if nv == 0:
                    if sub == 0:
                        break
                    sub = (sub - 1) & R
                    continue
                qc = (pc[:, None] + fv.c[None, :]).ravel()
                qg = (pg[:, None] + fv.g[None, :]).ravel()
                jj = np.repeat(pj, nv)
                pv = np.tile(np.arange(nv, dtype=np.int64), len(pc))
            if UB is not None:
                keep = ~estrit_dominado(UB.c, UB.g, qc + ICc[U], qg + IGc[U])
                if not keep.all():
                    qc, qg, jj, pv = qc[keep], qg[keep], jj[keep], pv[keep]
            if len(qc):
                cs.append(qc); gs.append(qg); js.append(jj); ps.append(pv)
                As.append(np.full(len(qc), A, np.int64))
            if sub == 0:
                break
            sub = (sub - 1) & R
        if not cs:
            return Frente(*(np.zeros(0, np.int64),) * 5, k)
        c = np.concatenate(cs); g = np.concatenate(gs)
        idx = nd(c, g)
        return Frente(c[idx], g[idx], np.concatenate(As)[idx], np.concatenate(js)[idx],
                      np.concatenate(ps)[idx], k)

    lin = np.arange(n)

    def grava(K):
        fr = niv[K][FULL]
        X = np.zeros((len(fr.c), n), np.int64)
        for p in range(len(fr.c)):
            obj, U, q = fr, FULL, p
            while True:
                A = int(obj.A[q]); j = int(obj.j[q]); pv = int(obj.prev[q])
                for i in range(n):
                    if A >> i & 1:
                        X[p, i] = j
                V = U ^ A
                if V == 0:
                    assert pv == -1
                    break
                obj, U, q = niv[obj.lev - 1][V], V, pv
        c = C[lin, X].sum(1)
        g = G[lin, X].sum(1)
        assert np.array_equal(c, fr.c) and np.array_equal(g, fr.g), f'K={K}: reconstrucao divergente'
        nf = np.array([len(set(r)) for r in X])
        assert nf.max() <= K, f'K={K}: solucao com {nf.max()} fornecedores'
        assert len(nd(c, g)) == len(c), f'K={K}: frente com pontos dominados'
        with open(os.path.join(out, f'frente_exata_K{K}.csv'), 'w', newline='', encoding='utf-8') as fh:
            w = csv.writer(fh)
            w.writerow(['custo', 'gwp', 'n_fornecedores'] + [f'x{i + 1}' for i in range(n)])
            for p in range(len(c)):
                w.writerow([f'{c[p] / 1e6:.6f}', f'{g[p] / 1e9:.9f}', int(nf[p])] + [int(v) + 1 for v in X[p]])

    grava(1)
    for k in range(2, a.Kmax + 1):
        tk = time.time()
        UB = niv[k - 1][FULL]
        niv[k] = {}
        niv[k][FULL] = calcula(k, FULL, UB)
        if k < a.Kmax:
            for U in range(1, FULL):
                niv[k][U] = niv[k - 1][U] if pop[U] < k else calcula(k, U, UB)
        tams = [len(f.c) for U, f in niv[k].items() if U != FULL]
        info = {'k': k, 'pontos': int(len(niv[k][FULL].c)), 'seg': round(time.time() - tk, 1),
                'parcial_medio': float(np.mean(tams)) if tams else 0.0, 'parcial_max': int(max(tams)) if tams else 0}
        resumo['niveis'].append(info)
        print(f"nivel {k}: F_{k}(todos) = {info['pontos']} pts, parciais medio {info['parcial_medio']:.1f} "
              f"max {info['parcial_max']} [{info['seg']}s]", flush=True)
        grava(k)
        with open(os.path.join(out, 'resumo_dp.json'), 'w', encoding='utf-8') as fh:
            json.dump(resumo, fh, indent=1)

    resumo['seg_total'] = round(time.time() - t0, 1)
    resumo['pontos_por_K'] = {K: int(len(niv[K][FULL].c)) for K in range(1, a.Kmax + 1)}
    with open(os.path.join(out, 'resumo_dp.json'), 'w', encoding='utf-8') as fh:
        json.dump(resumo, fh, indent=1)
    print(json.dumps(resumo['pontos_por_K']), f"total {resumo['seg_total']}s", flush=True)


if __name__ == '__main__':
    main()
