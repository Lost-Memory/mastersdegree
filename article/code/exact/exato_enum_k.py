"""Frente exata do regime de consolidacao para K pequeno (2 ou 3) por enumeracao dos conjuntos de K
fornecedores, independente do MILP.

Toda solucao com no maximo K fornecedores distintos usa um subconjunto S de tamanho K (solucoes com
menos fornecedores estao contidas em algum S). Para cada S, a frente e a soma de Pareto das opcoes nao
dominadas de cada insumo entre os fornecedores de S. Poda: o ponto ideal de S (soma dos minimos de
custo e de GWP por insumo) e comparado com a frente corrente do processo, de forma vetorizada para
todos os S que comecam pelo mesmo fornecedor a; na expansao, cada ponto parcial e podado se o parcial
mais o ideal do restante for fracamente dominado. Aritmetica inteira exata (custo x 1e6, GWP x 1e9).
A frente de cada processo pode ser semeada com uma frente conhecida para K' <= K (--semente), cujas
solucoes sao viaveis tambem para K.

Uso: python exato_enum_k.py --K 3 --out out_K3_enum [--workers 4] [--semente out_K2_enum/frente_exata_K2_enum.csv]
Package: Custos.csv and GWP.csv are read from the folder of this script or, if absent there, from
<repository root>/data. Relative --out paths are taken relative to the folder of this script.
"""
import argparse, bisect, csv, itertools, json, os, time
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


class Frente:
    """Conjunto nao dominado ordenado por f1 crescente (f2 decrescente)."""
    def __init__(self):
        self.f1, self.f2, self.sol = [], [], []

    def dominado(self, a, b):
        k = bisect.bisect_right(self.f1, a) - 1
        return k >= 0 and self.f2[k] <= b

    def dominados_vet(self, A, B):
        """Vetorizado: True onde existe ponto com f1<=A e f2<=B."""
        if not self.f1:
            return np.zeros(len(A), bool)
        f1 = np.array(self.f1, dtype=np.int64); f2 = np.array(self.f2, dtype=np.int64)
        k = np.searchsorted(f1, A, side='right') - 1
        ok = k >= 0
        out = np.zeros(len(A), bool)
        out[ok] = f2[k[ok]] <= B[ok]
        return out

    def inserir(self, a, b, s):
        if self.dominado(a, b):
            return False
        k = bisect.bisect_left(self.f1, a)
        j = k
        while j < len(self.f1) and self.f2[j] >= b:
            j += 1
        del self.f1[k:j]; del self.f2[k:j]; del self.sol[k:j]
        self.f1.insert(k, a); self.f2.insert(k, b); self.sol.insert(k, s)
        return True


def semear(fr, arq, C, G):
    if not arq:
        return
    with open(arq, newline='', encoding='utf-8') as fh:
        for r in csv.DictReader(fh):
            esc = [int(r[f'x{i+1}']) for i in range(C.shape[0])]
            idx = np.array(esc) - 1
            fr.inserir(int(C[np.arange(C.shape[0]), idx].sum()), int(G[np.arange(C.shape[0]), idx].sum()), esc)


def expandir(fr, C, G, S):
    n = C.shape[0]
    cs, gs = C[:, S], G[:, S]                      # n x |S|
    mc, mg = cs.min(1), gs.min(1)
    rc = np.r_[np.cumsum(mc[::-1])[::-1], 0]; rg = np.r_[np.cumsum(mg[::-1])[::-1], 0]
    parc = [(0, 0, ())]
    for i in range(n):
        # opcoes nao dominadas do insumo i dentro de S
        op = sorted({(int(cs[i, t]), int(gs[i, t])): S[t] for t in range(len(S))}.items())
        opts, melhor = [], None
        for (c, g), s in op:
            if melhor is None or g < melhor:
                opts.append((c, g, s)); melhor = g
        r1, r2 = int(rc[i + 1]), int(rg[i + 1])
        novo = []
        for (p1, p2, e) in parc:
            for (o1, o2, s) in opts:
                q1, q2 = p1 + o1, p2 + o2
                if fr.dominado(q1 + r1, q2 + r2):
                    continue
                novo.append((q1, q2, e + (s,)))
        if not novo:
            return
        novo.sort()
        filt, melhor = [], None
        for t in novo:
            if melhor is None or t[1] < melhor:
                filt.append(t); melhor = t[1]
        parc = filt
    for (p1, p2, e) in parc:
        fr.inserir(p1, p2, [s + 1 for s in e])


def prefixos(K, a, F):
    """Prefixos (a, ...) de tamanho max(1, K-2) que comecam em a, em ordem crescente."""
    L = max(1, K - 2)
    if L == 1:
        yield (a,)
    else:
        for resto in itertools.combinations(range(a + 1, F), L - 1):
            yield (a,) + resto


def trabalho(args):
    K, firsts, semente = args
    C, G = carregar()
    n, F = C.shape
    fr = Frente()
    semear(fr, semente, C, G)
    ncj = nexp = 0
    T = K - max(1, K - 2)            # tamanho da cauda vetorizada (1 para K=2, 2 para K>=3)
    for a in firsts:
        for pre in prefixos(K, a, F):
            ini = pre[-1] + 1
            if T == 1:
                cauda = np.arange(ini, F).reshape(-1, 1)
            else:
                iu, ju = np.triu_indices(F - ini, k=1)
                cauda = np.c_[iu + ini, ju + ini]
            if len(cauda) == 0:
                continue
            ncj += len(cauda)
            pc = C[:, list(pre)].min(1); pg = G[:, list(pre)].min(1)
            mc = np.minimum(pc[:, None], C[:, cauda[:, 0]]); mg = np.minimum(pg[:, None], G[:, cauda[:, 0]])
            for t in range(1, T):
                np.minimum(mc, C[:, cauda[:, t]], out=mc)
                np.minimum(mg, G[:, cauda[:, t]], out=mg)
            I1, I2 = mc.sum(0), mg.sum(0)
            vivos = np.nonzero(~fr.dominados_vet(I1, I2))[0]
            for j in vivos:
                if fr.dominado(int(I1[j]), int(I2[j])):   # a frente pode ter melhorado
                    continue
                S = list(pre) + cauda[j].tolist()
                nexp += 1
                expandir(fr, C, G, S)
    return {'f1': fr.f1, 'f2': fr.f2, 'sol': fr.sol, 'conjuntos': ncj, 'expandidos': nexp}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--K', type=int, required=True)
    ap.add_argument('--out', required=True)
    ap.add_argument('--workers', type=int, default=4)
    ap.add_argument('--semente', default=None)
    a = ap.parse_args()
    out = os.path.join(AQUI, a.out); os.makedirs(out, exist_ok=True)
    C, G = carregar(); n, F = C.shape
    t0 = time.time()
    # distribui os primeiros fornecedores em zigue-zague (o numero de conjuntos por 'a' decresce)
    ng = a.workers * 8
    grupos = [[] for _ in range(ng)]
    for k, x in enumerate(range(F)):
        g = k % (2 * ng); g = g if g < ng else 2 * ng - 1 - g
        grupos[g].append(x)
    semente = os.path.join(AQUI, a.semente) if a.semente else None
    from multiprocessing import Pool
    fr = Frente(); tot_c = tot_e = 0
    with Pool(a.workers) as pool:
        for r in pool.imap_unordered(trabalho, [(a.K, g, semente) for g in grupos]):
            tot_c += r['conjuntos']; tot_e += r['expandidos']
            for x, y, s in zip(r['f1'], r['f2'], r['sol']):
                fr.inserir(x, y, s)
    # conferencia: recalcula cada ponto e o numero de fornecedores distintos
    for x, y, s in zip(fr.f1, fr.f2, fr.sol):
        idx = np.array(s) - 1
        assert int(C[np.arange(n), idx].sum()) == x and int(G[np.arange(n), idx].sum()) == y
        assert len(set(s)) <= a.K
    with open(os.path.join(out, f'frente_exata_K{a.K}_enum.csv'), 'w', newline='', encoding='utf-8') as fh:
        w = csv.writer(fh)
        w.writerow(['custo', 'gwp', 'n_fornecedores'] + [f'x{i+1}' for i in range(n)])
        for x, y, s in zip(fr.f1, fr.f2, fr.sol):
            w.writerow([f'{x/1e6:.6f}', f'{y/1e9:.9f}', len(set(s))] + s)
    res = {'K': a.K, 'n_pontos': len(fr.f1), 'conjuntos': tot_c, 'expandidos': tot_e,
           'segundos': time.time() - t0, 'semente': a.semente}
    json.dump(res, open(os.path.join(out, f'resumo_K{a.K}_enum.json'), 'w'), indent=1)
    print(res, flush=True)


if __name__ == '__main__':
    main()
