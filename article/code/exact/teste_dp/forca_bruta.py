"""Independent brute-force cross-check of exato_dp.py (exact bi-objective fronts with <= K suppliers).

Problem: n inputs, F suppliers, x_i in {0..F-1}; minimize f1 = sum C[i, x_i], f2 = sum G[i, x_i]
(int64, exact), subject to |{x_1..x_n}| <= K.

Exact methods implemented here, written from scratch (nothing is imported from exato_dp except to
run it as the system under test):
  (1) enum_total        every one of the F^n assignments (tiny instances only), grouped by number of
                         distinct suppliers, then a nondominance filter (pure Python).
  (2) subconj_py        every supplier subset S with |S| = min(K, F); the front of S is the Pareto sum,
                         over inputs, of each input's nondominated options among S; union over S; ND
                         filter (pure Python, no pruning).
  (2') subconj_np       same as (2) in numpy, optionally with a safe pruning (a subset, or a partial sum,
                         whose lower bound is weakly dominated by an already-found feasible point is
                         skipped). Validated against (1) and (2).
  (3) minkowski_livre   K >= min(n, F): constraint inactive, front = Pareto sum of per-input fronts over
                         all suppliers (used as an extra check of the last K).

Subcommands:
  autoteste                      ND filters and dominance test against O(N^2) naive versions
  sinteticos --n-inst N --seed s tiny random instances: (1) == (2) == (2') == DP for every K = 1..n
  real --Fp 12                   first F' suppliers of the real instance, K = 1..13
  amostra --tam 15 --seed s      random sample of suppliers of the real instance, K = 1..13

Package: the real instance (Custos.csv, GWP.csv) is read from the folder above this one or, if
absent there, from <repository root>/data; results go to fb_saida/ next to this script.
"""
import argparse
import contextlib
import csv
import io
import itertools
import json
import os
import sys
import time

sys.dont_write_bytecode = True  # nao criar __pycache__ em exato/ ao importar exato_dp

import numpy as np

AQUI = os.path.dirname(os.path.abspath(__file__))
EXATO = os.path.dirname(AQUI)
SAIDA = os.path.join(AQUI, 'fb_saida')
I64MAX = np.iinfo(np.int64).max


# ----------------------------------------------------------------------------------------------
# filtros de nao dominancia (minimizacao nos dois objetivos; conjunto = vetores distintos)
# ----------------------------------------------------------------------------------------------
def nd_py(pontos):
    """Lista ordenada (c crescente) dos vetores distintos nao dominados. Varredura: em ordem (c, g)
    crescente, um ponto e nao dominado sse seu g e menor que o g de todos os anteriores."""
    out = []
    melhor_g = None
    for c, g in sorted(set(pontos)):
        if melhor_g is None or g < melhor_g:
            out.append((c, g))
            melhor_g = g
    return out


def nd_ingenuo(pontos):
    P = set(pontos)
    return sorted(p for p in P if not any(q != p and q[0] <= p[0] and q[1] <= p[1] for q in P))


def nd_np(c, g):
    c = np.asarray(c, np.int64)
    g = np.asarray(g, np.int64)
    if c.size == 0:
        return c[:0].copy(), g[:0].copy()
    o = np.lexsort((g, c))
    c, g = c[o], g[o]
    ant = np.empty_like(g)
    ant[0] = I64MAX
    ant[1:] = np.minimum.accumulate(g)[:-1]
    m = g < ant
    return c[m], g[m]


def fracamente_dominado(fc, fg, bc, bg):
    """fc estritamente crescente, fg estritamente decrescente (conjunto ND). True onde existe u na
    frente com u_c <= b_c e u_g <= b_g (u pode ser igual a b)."""
    bc = np.asarray(bc, np.int64)
    bg = np.asarray(bg, np.int64)
    res = np.zeros(bc.shape[0], bool)
    if len(fc) == 0 or bc.shape[0] == 0:
        return res
    k = np.searchsorted(fc, bc, side='right') - 1
    ok = k >= 0
    res[ok] = fg[k[ok]] <= bg[ok]
    return res


# ----------------------------------------------------------------------------------------------
# metodo (1): enumeracao completa das F^n atribuicoes
# ----------------------------------------------------------------------------------------------
def frentes_enum_total(C, G):
    n, F = C.shape
    assert F ** n <= 50000, 'enum_total so para instancias minusculas'
    Cl, Gl = C.tolist(), G.tolist()
    por_d = {}
    for x in itertools.product(range(F), repeat=n):
        d = len(set(x))
        c = 0
        g = 0
        for i in range(n):
            c += Cl[i][x[i]]
            g += Gl[i][x[i]]
        por_d.setdefault(d, set()).add((c, g))
    res = {}
    acum = set()
    for K in range(1, n + 1):
        acum |= por_d.get(K, set())
        res[K] = nd_py(acum)
    return res


# ----------------------------------------------------------------------------------------------
# metodo (2): enumeracao dos subconjuntos de fornecedores de tamanho min(K, F)
# ----------------------------------------------------------------------------------------------
def frente_subconj_py(C, G, K):
    n, F = C.shape
    Cl, Gl = C.tolist(), G.tolist()
    uniao = set()
    for S in itertools.combinations(range(F), min(K, F)):
        acc = [(0, 0)]
        for i in range(n):
            opc = nd_py([(Cl[i][j], Gl[i][j]) for j in S])
            acc = nd_py([(a + c, b + g) for (a, b) in acc for (c, g) in opc])
        uniao.update(acc)
    return nd_py(uniao)


def frente_subconj_np(C, G, K, poda=True, semente=None, lote=20000, limite_seg=None, casco=False):
    """Retorna (fc, fg, estat) ou (None, None, estat) se estourar limite_seg.
    semente: pontos viaveis para este K (ex.: frente de K-1), usados so para podar e entram na uniao.
    casco: alem do ideal, usa somas ponderadas inteiras W_ab(S) = sum_i min_{j in S}(a c_ij + b g_ij) como limite:
    todo ponto p de S satisfaz p >= ideal(S) e a p_c + b p_g >= W_ab(S). S e pulado se nenhum canto da regiao
    nao dominada pela frente atual (pontos inteiros maximais nao fracamente dominados) satisfaz esses limites;
    como a regiao de limites e fechada para cima, nenhum ponto de S pode entao ser novo."""
    t0 = time.time()
    n, F = C.shape
    m = min(K, F)
    if semente is not None:
        fc, fg = nd_np(*semente)
    else:
        fc, fg = np.zeros(0, np.int64), np.zeros(0, np.int64)
    est = {'subconjuntos': 0, 'pulados_lote': 0, 'pulados': 0, 'avaliados': 0}
    usa_casco = poda and casco
    if usa_casco:
        pesos = pesos_casco(fc, fg)
        PA = np.array([p_[0] for p_ in pesos], np.int64)
        PB = np.array([p_[1] for p_ in pesos], np.int64)
        MS = [a_ * C + b_ * G for a_, b_ in pesos]
        est['pesos'] = len(pesos)
    zc = zg = None
    it = itertools.combinations(range(F), m)
    while True:
        bloco = list(itertools.islice(it, lote))
        if not bloco:
            break
        S_arr = np.array(bloco, np.int64).reshape(len(bloco), m)
        est['subconjuntos'] += len(bloco)
        if poda:
            idc = C[:, S_arr].min(axis=2).sum(axis=0)
            idg = G[:, S_arr].min(axis=2).sum(axis=0)
            if usa_casco:
                W = np.stack([M_[:, S_arr].min(axis=2).sum(axis=0) for M_ in MS])  # pesos x bloco
            vivo = np.flatnonzero(~fracamente_dominado(fc, fg, idc, idg))
            est['pulados_lote'] += len(bloco) - len(vivo)
            rank = np.argsort(np.argsort(idc[vivo])) + np.argsort(np.argsort(idg[vivo]))
            ordem = vivo[np.argsort(rank, kind='stable')]
        else:
            ordem = np.arange(len(bloco))
        for s in ordem:
            if limite_seg is not None and time.time() - t0 > limite_seg:
                return None, None, est
            S = S_arr[s]
            CS, GS = C[:, S], G[:, S]
            if poda:
                rc = np.zeros(n + 1, np.int64)
                rg = np.zeros(n + 1, np.int64)
                rc[:n] = np.cumsum(CS.min(axis=1)[::-1])[::-1]
                rg[:n] = np.cumsum(GS.min(axis=1)[::-1])[::-1]
                if fracamente_dominado(fc, fg, rc[:1], rg[:1])[0]:
                    est['pulados'] += 1
                    continue
                if usa_casco and len(fc):
                    if zc is None:
                        zc, zg = cantos(fc, fg)
                    k_lo = int(np.searchsorted(zc, idc[s], side='left'))
                    k_hi = int(np.searchsorted(-zg, -idg[s], side='right')) - 1
                    if k_lo > k_hi:
                        est['pulados'] += 1
                        continue
                    zcs, zgs = zc[k_lo:k_hi + 1], zg[k_lo:k_hi + 1]
                    ok = (PA[:, None] * zcs[None, :] + PB[:, None] * zgs[None, :] >= W[:, s][:, None]).all(axis=0)
                    if not ok.any():
                        est['pulados'] += 1
                        continue
            est['avaliados'] += 1
            ac = np.zeros(1, np.int64)
            ag = np.zeros(1, np.int64)
            for i in range(n):
                oc, og = nd_np(CS[i], GS[i])
                ac, ag = nd_np((ac[:, None] + oc[None, :]).ravel(), (ag[:, None] + og[None, :]).ravel())
                if poda:
                    keep = ~fracamente_dominado(fc, fg, ac + rc[i + 1], ag + rg[i + 1])
                    ac, ag = ac[keep], ag[keep]
                    if ac.size == 0:
                        break
            if ac.size:
                fc, fg = nd_np(np.concatenate([fc, ac]), np.concatenate([fg, ag]))
                zc = zg = None
    est['seg'] = round(time.time() - t0, 2)
    return fc, fg, est


INF_CANTO = 2 * 10**15  # maior que qualquer soma de objetivos das instancias usadas (< 3e11 na real)


def cantos(fc, fg):
    """Pontos inteiros maximais da regiao nao fracamente dominada pela frente ND (fc crescente, fg decrescente):
    (fc[0]-1, INF), (fc[k]-1, fg[k-1]-1) para k = 1..m-1, (INF, fg[m-1]-1). zc crescente, zg decrescente."""
    zc = np.concatenate([fc - 1, [INF_CANTO]]).astype(np.int64)
    zg = np.concatenate([[INF_CANTO], fg - 1]).astype(np.int64)
    return zc, zg


def pesos_casco(fc, fg, L=24, escala=1000):
    """Pesos inteiros (a, b) >= 0, max 1000: (1,0), (0,1) e razoes a/b tiradas das inclinacoes da semente.
    Qualquer escolha e valida (so afeta a forca da poda)."""
    pesos = {(1, 0), (0, 1), (1, 1)}
    if len(fc) >= 2:
        r = (-np.diff(fg)).astype(float) / np.diff(fc).astype(float)
        for q in np.quantile(r, np.linspace(0, 1, L)):
            if q >= 1:
                pesos.add((escala, max(1, int(round(escala / q)))))
            else:
                pesos.add((max(1, int(round(escala * q))), escala))
    else:
        for a_ in (1, 2, 4, 8, 16, 64):
            pesos.add((a_, 1)); pesos.add((1, a_))
    return sorted(pesos)


def frente_minkowski_livre(C, G):
    """Sem restricao de consolidacao: soma de Pareto das frentes por insumo sobre todos os fornecedores."""
    n, F = C.shape
    ac = np.zeros(1, np.int64)
    ag = np.zeros(1, np.int64)
    for i in range(n):
        oc, og = nd_np(C[i], G[i])
        ac, ag = nd_np((ac[:, None] + oc[None, :]).ravel(), (ag[:, None] + og[None, :]).ravel())
    return ac, ag


def frente_livre_dmin(C, G, max_nos=200000):
    """Frente sem restricao (U) e, para cada u em U, d(u) = menor numero de fornecedores distintos entre TODAS
    as atribuicoes que atingem u (None se a busca estourar max_nos). Toda atribuicao que atinge u usa, em cada
    insumo, um vetor nao dominado daquele insumo, e cada soma parcial e nao dominada na soma parcial (troca:
    senao haveria total estritamente melhor). Logo a busca para tras pelas frentes parciais e completa.
    Consequencias exatas: u em frente_K sempre que d(u) <= K; e frente_K = U para todo K >= max d(u)."""
    n, F = C.shape
    Cl, Gl = C.tolist(), G.tolist()
    nd_vet = []  # por insumo: {vetor nao dominado: [fornecedores com exatamente esse vetor]}
    for i in range(n):
        viz = {}
        for j in range(F):
            viz.setdefault((Cl[i][j], Gl[i][j]), []).append(j)
        nd_vet.append({v: viz[v] for v in nd_py(viz)})
    parciais = [{(0, 0)}]
    for i in range(n):
        parciais.append(set(nd_py([(a + c, b + g) for (a, b) in parciais[-1] for (c, g) in nd_vet[i]])))
    U = sorted(parciais[n])
    dmin = {}
    for u in U:
        melhor = [n + 1]
        nos = [0]
        estourou = [False]

        def busca(t, v, usados):
            nos[0] += 1
            if nos[0] > max_nos:
                estourou[0] = True
                return
            if len(usados) >= melhor[0]:
                return
            if t < 0:
                if v == (0, 0):
                    melhor[0] = len(usados)
                return
            for (c, g), forn in nd_vet[t].items():
                w = (v[0] - c, v[1] - g)
                if w in parciais[t]:
                    for j in forn:
                        busca(t - 1, w, usados | {j})

        busca(n - 1, u, frozenset())
        dmin[u] = None if estourou[0] or melhor[0] > n else melhor[0]
    return U, dmin


def como_conj(fc, fg):
    return set(zip((int(v) for v in fc), (int(v) for v in fg)))


# ----------------------------------------------------------------------------------------------
# sistema sob teste: exato_dp.main() com carregar() substituido
# ----------------------------------------------------------------------------------------------
def roda_dp(C, G, Kmax, pasta):
    if EXATO not in sys.path:
        sys.path.insert(0, EXATO)
    import exato_dp
    os.makedirs(pasta, exist_ok=True)
    original, argv = exato_dp.carregar, sys.argv
    Cc, Gc = np.array(C, np.int64), np.array(G, np.int64)
    exato_dp.carregar = lambda: (Cc.copy(), Gc.copy())
    sys.argv = ['x', '--Kmax', str(Kmax), '--out', pasta]
    buf = io.StringIO()
    erro = None
    t0 = time.time()
    try:
        with contextlib.redirect_stdout(buf):
            exato_dp.main()
    except BaseException as e:  # noqa: BLE001 - qualquer falha do DP e achado
        erro = f'{type(e).__name__}: {e}'
    finally:
        exato_dp.carregar, sys.argv = original, argv
    seg = time.time() - t0
    with open(os.path.join(pasta, 'fb_log_dp.txt'), 'w', encoding='utf-8') as fh:
        fh.write(buf.getvalue())
        if erro:
            fh.write('\nERRO: ' + erro + '\n')
    return erro, seg


def le_frente_dp(pasta, K, C, G):
    """Conjunto de vetores inteiros da frente do DP para K, e problemas encontrados ao reconferir cada linha
    (objetivos recalculados a partir de x, numero de fornecedores distintos <= K, duplicatas)."""
    caminho = os.path.join(pasta, f'frente_exata_K{K}.csv')
    if not os.path.exists(caminho):
        return None, [f'arquivo ausente: {caminho}']
    n = C.shape[0]
    pts, probs = [], []
    with open(caminho, encoding='utf-8') as fh:
        r = csv.reader(fh)
        cab = next(r)
        if cab[:2] != ['custo', 'gwp']:
            probs.append(f'cabecalho inesperado {cab[:3]}')
        for row in r:
            c = round(float(row[0]) * 1e6)
            g = round(float(row[1]) * 1e9)
            nf = int(row[2])
            x = [int(v) - 1 for v in row[3:3 + n]]
            cc = int(sum(int(C[i, x[i]]) for i in range(n)))
            gg = int(sum(int(G[i, x[i]]) for i in range(n)))
            d = len(set(x))
            if (cc, gg) != (c, g):
                probs.append(f'K={K}: linha {row[:3]} recalculada = ({cc},{gg}) != ({c},{g})')
            if d != nf or d > K:
                probs.append(f'K={K}: linha {row[:3]} usa {d} fornecedores (declarado {nf})')
            pts.append((c, g))
    if len(set(pts)) != len(pts):
        probs.append(f'K={K}: {len(pts) - len(set(pts))} vetores repetidos')
    return set(pts), probs


def diferencas(nome, K, dp, ref, maxlist=8):
    so_dp = sorted(dp - ref)
    so_ref = sorted(ref - dp)
    if not so_dp and not so_ref:
        return None
    return {'instancia': nome, 'K': K, 'n_dp': len(dp), 'n_ref': len(ref),
            'so_no_dp': so_dp[:maxlist], 'so_na_forca_bruta': so_ref[:maxlist],
            'qtd_so_no_dp': len(so_dp), 'qtd_so_na_forca_bruta': len(so_ref)}


# ----------------------------------------------------------------------------------------------
# autoteste dos filtros
# ----------------------------------------------------------------------------------------------
def cmd_autoteste(a):
    rng = np.random.default_rng(a.seed)
    falhas = 0
    for t in range(a.rep):
        N = int(rng.integers(0, 40))
        hi = int(rng.choice([2, 4, 10, 1000]))
        c = rng.integers(0, hi, N)
        g = rng.integers(0, hi, N)
        P = list(zip(c.tolist(), g.tolist()))
        ref = nd_ingenuo(P)
        if nd_py(P) != ref:
            falhas += 1
            print('nd_py falhou', P)
        fc, fg = nd_np(c, g)
        if list(zip(fc.tolist(), fg.tolist())) != ref:
            falhas += 1
            print('nd_np falhou', P)
        M = int(rng.integers(0, 30))
        bc = rng.integers(0, hi, M)
        bg = rng.integers(0, hi, M)
        got = fracamente_dominado(fc, fg, bc, bg)
        exp = np.array([any(u[0] <= x and u[1] <= y for u in P) for x, y in zip(bc.tolist(), bg.tolist())], bool)
        if not np.array_equal(got, exp):
            falhas += 1
            print('fracamente_dominado falhou', P, bc, bg)
    print(f'autoteste: {a.rep} casos, {falhas} falhas')
    return falhas


# ----------------------------------------------------------------------------------------------
# instancias sinteticas minusculas
# ----------------------------------------------------------------------------------------------
TIPOS = ['empates_0a3', 'empates_0a1', 'negcorr_exata', 'negcorr_ruido', 'uniforme', 'colunas_duplicadas',
         'linhas_estruturadas', 'constante_por_linha']


def gera(rng, tipo, n, F):
    if tipo == 'empates_0a3':
        C = rng.integers(0, 4, (n, F)); G = rng.integers(0, 4, (n, F))
    elif tipo == 'empates_0a1':
        C = rng.integers(0, 2, (n, F)); G = rng.integers(0, 2, (n, F))
    elif tipo == 'negcorr_exata':  # g = R - c: toda atribuicao tem c + g constante
        R = int(rng.choice([3, 7, 1000]))
        C = rng.integers(0, R + 1, (n, F)); G = R - C
    elif tipo == 'negcorr_ruido':
        R = int(rng.choice([3, 10, 10**6]))
        C = rng.integers(0, R + 1, (n, F)); G = R - C + rng.integers(0, max(2, R // 5), (n, F))
    elif tipo == 'uniforme':
        C = rng.integers(0, 10**6, (n, F)); G = rng.integers(0, 10**6, (n, F))
    elif tipo == 'colunas_duplicadas':
        C = rng.integers(0, 6, (n, F)); G = rng.integers(0, 6, (n, F))
        for _ in range(int(rng.integers(1, F + 1))):
            a_, b_ = rng.integers(0, F, 2)
            C[:, b_] = C[:, a_]; G[:, b_] = G[:, a_]
    elif tipo == 'linhas_estruturadas':  # cada insumo: custo cresce e GWP cai com o indice, inclinacoes distintas
        a_ = rng.integers(1, 5, (n, 1)); b_ = rng.integers(1, 5, (n, 1))
        perm = np.array([rng.permutation(F) for _ in range(n)])
        C = a_ * perm; G = b_ * (F - 1 - perm)
    elif tipo == 'constante_por_linha':
        C = np.repeat(rng.integers(0, 4, (n, 1)), F, 1); G = rng.integers(0, 3, (n, F))
        if rng.random() < 0.5:
            C, G = G, C
    else:
        raise ValueError(tipo)
    return np.asarray(C, np.int64), np.asarray(G, np.int64)


def cmd_sinteticos(a):
    rng = np.random.default_rng(a.seed)
    raiz = os.path.join(SAIDA, f'sint_seed{a.seed}')
    os.makedirs(raiz, exist_ok=True)
    resumo = {'instancias': 0, 'comparacoes_dp_K': 0, 'divergencias_dp': [], 'divergencias_internas': [],
              'problemas_linhas_dp': [], 'erros_dp': [], 'por_tipo': {}, 'pontos_total_por_K': 0}
    t0 = time.time()
    for t in range(a.n_inst):
        tipo = TIPOS[t % len(TIPOS)]
        n = int(rng.integers(3, 7))
        F = int(rng.integers(2, 7))
        C, G = gera(rng, tipo, n, F)
        nome = f'sint_{t:04d}_{tipo}_n{n}_F{F}'
        pasta = os.path.join(raiz, nome)
        os.makedirs(pasta, exist_ok=True)
        with open(os.path.join(pasta, 'fb_instancia.json'), 'w', encoding='utf-8') as fh:
            json.dump({'C': C.tolist(), 'G': G.tolist()}, fh)
        # forca bruta, todas as variantes
        f1 = frentes_enum_total(C, G)
        ant = None
        ant_c = None
        for K in range(1, n + 1):
            r1 = set(f1[K])
            r2 = set(frente_subconj_py(C, G, K))
            r3 = como_conj(*frente_subconj_np(C, G, K, poda=False)[:2])
            fc4, fg4, _ = frente_subconj_np(C, G, K, poda=True, semente=ant)
            r4 = como_conj(fc4, fg4)
            ant = (fc4, fg4)  # a variante com poda usa a propria frente de K-1 como semente
            fc6, fg6, _ = frente_subconj_np(C, G, K, poda=True, semente=ant_c, casco=True)
            r6 = como_conj(fc6, fg6)
            ant_c = (fc6, fg6)
            for rot, r in (('subconj_py', r2), ('subconj_np', r3), ('subconj_np_poda', r4), ('subconj_np_casco', r6)):
                d = diferencas(nome, K, r, r1)
                if d:
                    d['metodo'] = rot
                    resumo['divergencias_internas'].append(d)
            if K >= min(n, F):
                r5 = como_conj(*frente_minkowski_livre(C, G))
                d = diferencas(nome, K, r5, r1)
                if d:
                    d['metodo'] = 'minkowski_livre'
                    resumo['divergencias_internas'].append(d)
        # DP
        erro, seg = roda_dp(C, G, n, pasta)
        if erro:
            resumo['erros_dp'].append({'instancia': nome, 'erro': erro})
        for K in range(1, n + 1):
            dp, probs = le_frente_dp(pasta, K, C, G)
            resumo['problemas_linhas_dp'].extend(f'{nome}: {p}' for p in probs)
            resumo['comparacoes_dp_K'] += 1
            resumo['pontos_total_por_K'] += len(f1[K])
            if dp is None:
                continue
            d = diferencas(nome, K, dp, set(f1[K]))
            if d:
                resumo['divergencias_dp'].append(d)
        resumo['instancias'] += 1
        pt = resumo['por_tipo'].setdefault(tipo, {'instancias': 0, 'K': 0})
        pt['instancias'] += 1
        pt['K'] += n
    resumo['seg'] = round(time.time() - t0, 1)
    with open(os.path.join(raiz, 'fb_resumo.json'), 'w', encoding='utf-8') as fh:
        json.dump(resumo, fh, indent=1, default=str)
    print(json.dumps({k: (v if not isinstance(v, list) else len(v)) for k, v in resumo.items()}, default=str))
    for chave in ('divergencias_dp', 'divergencias_internas', 'problemas_linhas_dp', 'erros_dp'):
        for item in resumo[chave][:20]:
            print(chave, json.dumps(item, default=str))


# ----------------------------------------------------------------------------------------------
# instancia real reduzida
# ----------------------------------------------------------------------------------------------
def _arq_dados(nome):
    """Custos.csv / GWP.csv: first the folder above this script (article/code/exact), then <repository root>/data."""
    from pathlib import Path
    p = Path(EXATO) / nome
    return str(p) if p.is_file() else str(Path(__file__).resolve().parents[4] / 'data' / nome)


def le_real():
    def ler(nome, esc):
        with open(_arq_dados(nome), encoding='utf-8') as fh:
            linhas = list(csv.reader(fh))
        return np.array([[int(round(float(v) * esc)) for v in r[1:]] for r in linhas[1:]], dtype=np.int64)
    return ler('Custos.csv', 10**6), ler('GWP.csv', 10**9)


def compara_real(nome, C, G, Kmax, metodos, limite_seg, pasta, Ksub_max=None, dp_Kmax=None, so_comparar=False):
    os.makedirs(pasta, exist_ok=True)
    n, F = C.shape
    res = {'instancia': nome, 'n': n, 'F': F, 'Kmax': Kmax, 'metodos': metodos, 'por_K': {},
           'divergencias_dp': [], 'divergencias_internas': [], 'problemas_linhas_dp': []}
    ref = {}
    sem = None
    sem_c = None
    U = dmin = None
    K0 = None
    if 'dmin' in metodos:
        t = time.time()
        U, dmin = frente_livre_dmin(C, G)
        K0 = None if any(v is None for v in dmin.values()) else max(dmin.values())
        hist = {}
        for v in dmin.values():
            hist[v] = hist.get(v, 0) + 1
        res['livre'] = {'pontos': len(U), 'K0': K0, 'hist_dmin': {str(k): hist[k] for k in sorted(hist, key=str)},
                        'seg': round(time.time() - t, 1)}
        print(nome, 'livre', json.dumps(res['livre']), flush=True)
    for K in range(1, Kmax + 1):
        info = {}
        conj = {}
        sub_ok = Ksub_max is None or K <= Ksub_max
        if 'py' in metodos and sub_ok:
            t = time.time()
            conj['subconj_py'] = set(frente_subconj_py(C, G, K))
            info['seg_py'] = round(time.time() - t, 1)
        if 'np' in metodos and sub_ok:
            fc, fg, est = frente_subconj_np(C, G, K, poda=False, limite_seg=limite_seg)
            info['est_np'] = est
            if fc is not None:
                conj['subconj_np'] = como_conj(fc, fg)
        if 'npp' in metodos and sub_ok:
            fc, fg, est = frente_subconj_np(C, G, K, poda=True, semente=sem, limite_seg=limite_seg)
            info['est_npp'] = est
            if fc is not None:
                conj['subconj_np_poda'] = como_conj(fc, fg)
        if 'npc' in metodos and sub_ok:
            fc, fg, est = frente_subconj_np(C, G, K, poda=True, semente=sem_c, limite_seg=limite_seg, casco=True)
            info['est_npc'] = est
            if fc is not None:
                conj['subconj_np_casco'] = como_conj(fc, fg)
                sem_c = (fc, fg)  # a variante com casco usa a propria frente de K-1 como semente
            else:
                sem_c = None
        if K >= min(n, F):
            conj['minkowski_livre'] = como_conj(*frente_minkowski_livre(C, G))
        if K0 is not None and K >= K0:
            conj['livre_dmin'] = set(U)  # frente_K = U para K >= max d(u)
        if dmin is not None:
            info['pontos_livre_com_d_le_K'] = sum(1 for v in dmin.values() if v is not None and v <= K)
        if conj:
            base_nome = next(iter(conj))
            base = conj[base_nome]
            for rot, r in conj.items():
                d = diferencas(nome, K, r, base)
                if d:
                    d['metodos'] = f'{rot} x {base_nome}'
                    res['divergencias_internas'].append(d)
            ref[K] = base
            info['ref'] = base_nome
            info['metodos_ok'] = sorted(conj)
            info['pontos'] = len(base)
            arr = sorted(base)
            sem = (np.array([p[0] for p in arr], np.int64), np.array([p[1] for p in arr], np.int64))
        else:
            sem = None  # sem frente de K, a poda de K+1 comeca do zero
            info['ref'] = None
        res['por_K'][K] = info
        print(nome, 'K', K, json.dumps(info, default=str), flush=True)
    dp_Kmax = Kmax if dp_Kmax is None else dp_Kmax
    res['dp_Kmax'] = dp_Kmax
    if so_comparar:  # DP ja rodado (possivelmente interrompido): compara os frente_exata_K*.csv existentes
        res['dp_seg'] = None
        res['dp_erro'] = 'nao executado aqui (so_comparar)'
    else:
        erro, seg = roda_dp(C, G, dp_Kmax, pasta)
        res['dp_seg'] = round(seg, 1)
        res['dp_erro'] = erro
        print(nome, 'DP', round(seg, 1), 's', erro or '', flush=True)
    for K in range(1, Kmax + 1):
        dp, probs = le_frente_dp(pasta, K, C, G)
        res['problemas_linhas_dp'].extend(probs)
        res['por_K'][K]['pontos_dp'] = None if dp is None else len(dp)
        if dp is not None and dmin is not None:
            obrig = {u for u, v in dmin.items() if v is not None and v <= K}
            falta = sorted(obrig - dp)
            res['por_K'][K]['contencao_livre_ok'] = not falta
            if falta:
                res['divergencias_dp'].append({'instancia': nome, 'K': K, 'tipo': 'ponto de U com d(u)<=K ausente no DP',
                                               'qtd': len(falta), 'exemplos': falta[:8]})
            if K in ref and not obrig <= ref[K]:
                res['divergencias_internas'].append({'instancia': nome, 'K': K, 'tipo': 'U com d<=K fora da forca bruta'})
        if dp is None or K not in ref:
            res['por_K'][K]['comparado'] = False
            continue
        res['por_K'][K]['comparado'] = True
        d = diferencas(nome, K, dp, ref[K])
        res['por_K'][K]['igual'] = d is None
        if d:
            res['divergencias_dp'].append(d)
    with open(os.path.join(pasta, 'fb_resumo_so_comparar.json' if so_comparar else 'fb_resumo.json'), 'w',
              encoding='utf-8') as fh:
        json.dump(res, fh, indent=1, default=str)
    print(nome, 'RESUMO', json.dumps({K: (v.get('pontos'), v.get('pontos_dp'), v.get('igual'), v.get('metodos_ok'), v.get('contencao_livre_ok'))
                                       for K, v in res['por_K'].items()}, default=str))
    print(nome, 'divergencias_dp', len(res['divergencias_dp']), 'internas', len(res['divergencias_internas']),
          'problemas_linhas', len(res['problemas_linhas_dp']))
    for d in res['divergencias_dp'] + res['divergencias_internas']:
        print('DIVERGENCIA', json.dumps(d, default=str))
    for p in res['problemas_linhas_dp'][:20]:
        print('PROBLEMA', p)
    return res


def escolhe_insumos(a, n):
    if a.n_insumos is None or a.n_insumos >= n:
        return np.arange(n), ''
    if a.insumos_seed is None:
        return np.arange(a.n_insumos), f'_ins1a{a.n_insumos}'
    rows = np.sort(np.random.default_rng(a.insumos_seed).choice(n, a.n_insumos, replace=False))
    return rows, f'_ins{a.n_insumos}seed{a.insumos_seed}'


def cmd_real(a):
    C, G = le_real()
    rows, suf = escolhe_insumos(a, C.shape[0])
    C, G = C[rows][:, :a.Fp].copy(), G[rows][:, :a.Fp].copy()
    nome = f'real_primeiros{a.Fp}{suf}'
    print(nome, 'insumos (1-based):', (rows + 1).tolist(), flush=True)
    Kmax = min(a.Kmax, C.shape[0])
    compara_real(nome, C, G, Kmax, a.metodos.split(','), a.limite_seg, os.path.join(SAIDA, nome), a.Ksub_max,
                 a.dp_Kmax, a.so_comparar)


def cmd_amostra(a):
    C, G = le_real()
    rng = np.random.default_rng(a.seed)
    cols = np.sort(rng.choice(C.shape[1], a.tam, replace=False))
    print('fornecedores sorteados (1-based):', (cols + 1).tolist(), flush=True)
    rows, suf = escolhe_insumos(a, C.shape[0])
    print('insumos (1-based):', (rows + 1).tolist(), flush=True)
    C, G = C[rows][:, cols].copy(), G[rows][:, cols].copy()
    nome = f'real_amostra{a.tam}_seed{a.seed}{suf}'
    pasta = os.path.join(SAIDA, nome)
    os.makedirs(pasta, exist_ok=True)
    with open(os.path.join(pasta, 'fb_fornecedores.json'), 'w', encoding='utf-8') as fh:
        json.dump((cols + 1).tolist(), fh)
    compara_real(nome, C, G, min(a.Kmax, C.shape[0]), a.metodos.split(','), a.limite_seg, pasta, a.Ksub_max,
                 a.dp_Kmax, a.so_comparar)


def main():
    ap = argparse.ArgumentParser()
    sp = ap.add_subparsers(dest='cmd', required=True)
    p = sp.add_parser('autoteste'); p.add_argument('--seed', type=int, default=1); p.add_argument('--rep', type=int, default=3000)
    p = sp.add_parser('sinteticos'); p.add_argument('--n-inst', type=int, default=320); p.add_argument('--seed', type=int, default=2026)
    for nome in ('real', 'amostra'):
        p = sp.add_parser(nome)
        p.add_argument('--Kmax', type=int, default=13)
        p.add_argument('--metodos', default='py,np,npp')
        p.add_argument('--limite-seg', type=float, default=None)
        p.add_argument('--Ksub-max', type=int, default=None, help='maior K para os metodos de subconjuntos')
        p.add_argument('--dp-Kmax', type=int, default=None, help='Kmax passado ao DP (padrao: --Kmax)')
        p.add_argument('--so-comparar', action='store_true', help='nao roda o DP; compara os CSVs ja gravados')
        p.add_argument('--n-insumos', type=int, default=None, help='usar so os primeiros N insumos (padrao: todos)')
        p.add_argument('--insumos-seed', type=int, default=None, help='sorteia os N insumos (padrao: os primeiros)')
        if nome == 'real':
            p.add_argument('--Fp', type=int, default=12)
        else:
            p.add_argument('--tam', type=int, default=15)
            p.add_argument('--seed', type=int, default=7)
    a = ap.parse_args()
    {'autoteste': cmd_autoteste, 'sinteticos': cmd_sinteticos, 'real': cmd_real, 'amostra': cmd_amostra}[a.cmd](a)


if __name__ == '__main__':
    main()
