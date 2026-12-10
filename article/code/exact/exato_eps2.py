"""Frente exata do problema com consolidacao (|{x_i}| <= K): epsilon-restricao, versao 2.

Mesma formulacao de exato_eps.py (MILP p-mediana desagregado, HiGHS com gap 0):
    etapa 1: min f1  s.a.  lo <= f2 <= eps
    etapa 2: min f2  s.a.  lo <= f2 <= eps,  f1 <= f1* + 5e-7     (lexicografica)
    eps <- f2(x*) - delta, ate a inviabilidade.
Diferencas em relacao a v1 (exato_eps.py, not included in this package):
  - f1* e f2(x*) vem da solucao DECODIFICADA em aritmetica inteira (custo x 1e6,
    GWP x 1e9 sao exatos para os dados), nao do produto com x relaxado;
  - os dados tem resolucao exata de 1e-9 no GWP e 1e-6 no custo; a linha de
    GWP e escalonada por 1e4 e a de custo (etapa 2) por 1e2, e o passo e
    delta = 9e-10: o proximo eps exclui o ponto atual com folga de 9x a
    tolerancia de viabilidade do MIP (1e-6) e inclui qualquer ponto com GWP
    menor em pelo menos uma unidade de resolucao. Assim a frente e completa
    na resolucao dos dados, e nao apenas para gaps maiores que delta;
  - a tolerancia da etapa 2 e absoluta (5e-7, metade da resolucao do custo);
  - os intervalos de f2 seguem os quantis de uma frente-guia (--guia), para
    equilibrar a carga entre processos.
Ao final, confere cada ponto em inteiros e grava a menor distancia em f2 entre
pontos consecutivos (deve ficar muito acima de delta).

Uso (from article/code/exact):
  python exato_eps2.py --K 5 --out out_K5 --guia ../../exact/verification/guide/guia_K5.csv \
      [--workers 12] [--chunks 96]
Package: Custos.csv and GWP.csv are read from the folder of this script or, if absent there, from
<repository root>/data. Relative --out paths are taken relative to the folder of this script.
In this package it is used as a module by extremos_K.py (MILP model of the lexicographic extremes);
the exact fronts of article/exact/fronts were computed by exato_dp.py.
"""
import argparse, csv, os, time, json
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy import sparse

AQUI = os.path.dirname(os.path.abspath(__file__))
ESC_G = 1e4       # escala da linha de GWP
ESC_C = 1e2       # escala da linha de custo na etapa 2
TOL_F1 = 5e-7     # metade da resolucao do custo (1e-6)


def _arq_dados(nome):
    """Custos.csv / GWP.csv: first the folder of this script, then <repository root>/data."""
    from pathlib import Path
    p = Path(AQUI) / nome
    return str(p) if p.is_file() else str(Path(__file__).resolve().parents[3] / 'data' / nome)


def carregar():
    def ler(nome):
        with open(_arq_dados(nome), encoding='utf-8') as fh:
            rows = list(csv.reader(fh))
        return [r[1:] for r in rows[1:]]
    cs, gs = ler('Custos.csv'), ler('GWP.csv')
    C = np.array([[float(v) for v in r] for r in cs])
    G = np.array([[float(v) for v in r] for r in gs])
    Ci = np.array([[int(round(float(v) * 1e6)) for v in r] for r in cs], dtype=np.int64)
    Gi = np.array([[int(round(float(v) * 1e9)) for v in r] for r in gs], dtype=np.int64)
    return C, G, Ci, Gi


def montar(C, K):
    n, F = C.shape
    nz = n * F
    nv = nz + F
    rows, cols, vals = [], [], []
    r = 0
    for i in range(n):
        for j in range(F):
            rows.append(r); cols.append(i * F + j); vals.append(1.0)
        r += 1
    n_assign = r
    for i in range(n):
        for j in range(F):
            rows += [r, r]; cols += [i * F + j, nz + j]; vals += [1.0, -1.0]
            r += 1
    for j in range(F):
        rows.append(r); cols.append(nz + j); vals.append(1.0)
    r += 1
    A = sparse.csr_matrix((vals, (rows, cols)), shape=(r, nv))
    lb = np.r_[np.ones(n_assign), -np.inf * np.ones(n * F), -np.inf]
    ub = np.r_[np.ones(n_assign), np.zeros(n * F), float(K)]
    return LinearConstraint(A, lb, ub), nv


class Modelo:
    def __init__(self, K):
        self.C, self.G, self.Ci, self.Gi = carregar()
        self.n, self.F = self.C.shape
        self.base, self.nv = montar(self.C, K)
        self.cvec = np.r_[self.C.ravel(), np.zeros(self.F)]
        self.gvec = np.r_[self.G.ravel(), np.zeros(self.F)]

    def resolver(self, obj, g_lo, g_hi, f1_hi=None, tl=3600):
        cons = [self.base, LinearConstraint(ESC_G * self.gvec[None, :], ESC_G * g_lo, ESC_G * g_hi)]
        if f1_hi is not None:
            cons.append(LinearConstraint(ESC_C * self.cvec[None, :], -np.inf, ESC_C * f1_hi))
        # O SciPy nao expoe mip_abs_gap; o padrao do HiGHS (1e-6, na unidade do objetivo) igualaria a
        # resolucao do custo e seria 1000x a do GWP. O objetivo e escalonado como a sua linha, de modo
        # que 1e-6 no objetivo escalonado fique abaixo da resolucao (1e-8 no custo, 1e-10 no GWP).
        esc = ESC_C if obj is self.cvec else (ESC_G if obj is self.gvec else 1.0)
        return milp(c=esc * obj, constraints=cons, integrality=np.ones(self.nv), bounds=Bounds(0, 1),
                    options={'mip_rel_gap': 0.0, 'time_limit': tl, 'presolve': True})

    def decodificar(self, x):
        esc = np.round(x[:self.n * self.F]).reshape(self.n, self.F).argmax(axis=1)
        f1i = int(self.Ci[np.arange(self.n), esc].sum())
        f2i = int(self.Gi[np.arange(self.n), esc].sum())
        return esc, f1i, f2i

    def lexico(self, g_lo, g_hi):
        """Ponto lexicografico (min f1, depois min f2) com f2 em [g_lo, g_hi]; None se inviavel."""
        r1 = self.resolver(self.cvec, g_lo, g_hi)
        if r1.status == 1:  # limite de tempo: tenta de novo com folga maior
            r1 = self.resolver(self.cvec, g_lo, g_hi, tl=6 * 3600)
        if r1.status == 2 or (r1.x is None and r1.status == 0):
            return None, 1
        if r1.status != 0:
            return {'erro': int(r1.status), 'msg': r1.message, 'g_hi': g_hi}, 1
        _, f1i, _ = self.decodificar(r1.x)
        r2 = self.resolver(self.gvec, g_lo, g_hi, f1_hi=f1i / 1e6 + TOL_F1)
        if r2.status == 1:
            r2 = self.resolver(self.gvec, g_lo, g_hi, f1_hi=f1i / 1e6 + TOL_F1, tl=6 * 3600)
        x = r2.x if (r2.status == 0 and r2.x is not None) else r1.x
        esc, f1i2, f2i = self.decodificar(x)
        return {'f1i': f1i2, 'f2i': f2i, 'esc': (esc + 1).tolist(), 'nsup': len(set(esc.tolist())),
                'lex_ok': bool(r2.status == 0)}, 2


def tarefa(args):
    K, lo, hi, delta, idx = args
    M = Modelo(K)
    pts, eps, nsolve, t0 = [], hi, 0, time.time()
    while eps >= lo:
        p, ns = M.lexico(lo, eps)
        nsolve += ns
        if p is None:
            break
        pts.append(p)
        if 'erro' in p:
            break
        novo = p['f2i'] / 1e9 - delta
        eps = min(novo, eps - delta)
    return {'idx': idx, 'lo': lo, 'hi': hi, 'pts': pts, 'nsolve': nsolve, 'seg': time.time() - t0}


def nd_inteiro(pts):
    P = sorted({(p['f1i'], p['f2i']): p for p in pts}.values(), key=lambda p: (p['f1i'], p['f2i']))
    out, melhor = [], None
    for p in P:
        if melhor is None or p['f2i'] < melhor:
            out.append(p); melhor = p['f2i']
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--K', type=int, required=True)
    ap.add_argument('--out', required=True)
    ap.add_argument('--guia', default=None)
    ap.add_argument('--workers', type=int, default=12)
    ap.add_argument('--chunks', type=int, default=96)
    ap.add_argument('--delta', type=float, default=9e-10)
    a = ap.parse_args()
    out = os.path.join(AQUI, a.out)
    os.makedirs(out, exist_ok=True)
    M = Modelo(a.K)
    t0 = time.time()
    # extremos: minimo de f2 (lexicografico) e f2 do ponto de custo minimo
    pmin, _ = M.lexico(-np.inf, np.inf)
    f2max = pmin['f2i'] / 1e9
    r = M.resolver(M.gvec, -np.inf, np.inf)
    _, _, f2i_min = M.decodificar(r.x)
    f2min = f2i_min / 1e9
    print(f'K={a.K} faixa f2 [{f2min:.9f}, {f2max:.9f}] em {time.time()-t0:.1f}s', flush=True)
    if a.guia:
        with open(a.guia, newline='') as fh:
            g = np.array(sorted(float(x['gwp']) for x in csv.DictReader(fh)))
        g = g[(g > f2min) & (g < f2max)]
        q = np.quantile(np.r_[f2min, g, f2max], np.linspace(0, 1, a.chunks + 1))
        bordas = np.unique(np.r_[f2min - 1e-6, q[1:-1], f2max + 1e-6])
    else:
        bordas = np.linspace(f2min - 1e-6, f2max + 1e-6, a.chunks + 1)
    # intervalos fechados [b_k, b_{k+1}] que se tocam (duplicatas saem no filtro final)
    jobs = [(a.K, float(bordas[k]), float(bordas[k + 1]), a.delta, k) for k in range(len(bordas) - 1)]
    print(f'{len(jobs)} intervalos', flush=True)
    from multiprocessing import Pool
    todos, log = [], []
    with Pool(a.workers) as pool:
        for res in pool.imap_unordered(tarefa, jobs):
            todos += [p for p in res['pts'] if 'f1i' in p]
            erros = [p for p in res['pts'] if 'erro' in p]
            log.append({k: res[k] for k in ('idx', 'lo', 'hi', 'nsolve', 'seg')} | {'npts': len(res['pts']), 'erros': erros})
            print(f"intervalo {res['idx']:3d}: {len(res['pts'])} pts, {res['nsolve']} MILPs, {res['seg']:.1f}s, erros={len(erros)}", flush=True)
    front = nd_inteiro(todos)
    g = np.array(sorted(p['f2i'] for p in front)) / 1e9
    c = np.array(sorted(p['f1i'] for p in front)) / 1e6
    gap_g = float(np.diff(g).min()) if len(g) > 1 else None
    gap_c = float(np.diff(c).min()) if len(c) > 1 else None
    with open(os.path.join(out, f'frente_exata_K{a.K}.csv'), 'w', newline='', encoding='utf-8') as fh:
        w = csv.writer(fh)
        w.writerow(['custo', 'gwp', 'n_fornecedores'] + [f'x{i+1}' for i in range(M.n)])
        for p in front:
            w.writerow([f"{p['f1i']/1e6:.6f}", f"{p['f2i']/1e9:.9f}", p['nsup']] + p['esc'])
    resumo = {'K': a.K, 'n_pontos': len(front), 'n_brutos': len(todos), 'segundos': time.time() - t0,
              'milps': sum(l['nsolve'] for l in log), 'delta': a.delta, 'tol_f1': TOL_F1, 'escala_gwp': ESC_G,
              'chunks': len(jobs), 'workers': a.workers, 'f2min': f2min, 'f2max': f2max,
              'menor_gap_gwp': gap_g, 'menor_gap_custo': gap_c,
              'max_fornecedores': max(p['nsup'] for p in front),
              'lex_falhou': sum(1 for p in todos if not p.get('lex_ok', True)),
              'erros': sum(len(l['erros']) for l in log),
              'intervalos': sorted(log, key=lambda l: l['idx'])}
    with open(os.path.join(out, f'resumo_K{a.K}.json'), 'w', encoding='utf-8') as fh:
        json.dump(resumo, fh, indent=1)
    print(f"K={a.K}: {len(front)} pontos ({len(todos)} brutos), {resumo['milps']} MILPs, {resumo['segundos']:.0f}s, "
          f"menor gap GWP {gap_g}, erros {resumo['erros']}", flush=True)


if __name__ == '__main__':
    main()
