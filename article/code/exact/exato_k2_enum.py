"""Frente exata do regime K=2 por enumeracao dos pares de fornecedores (verificacao independente do MILP).

Com no maximo dois fornecedores distintos, toda solucao usa um par {a, b} (o caso de um so
fornecedor esta contido em qualquer par que o inclua). Para cada par, a frente e a soma de Pareto
das opcoes nao dominadas de cada insumo entre a e b, com poda por dominancia contra a frente global
corrente (ponto parcial + ideal do restante). Aritmetica inteira exata (custo x 1e6, GWP x 1e9).

Uso: python exato_k2_enum.py --out out_K2_enum [--workers 12]
Package: Custos.csv and GWP.csv are read from the folder of this script or, if absent there, from
<repository root>/data. Relative --out paths are taken relative to the folder of this script.
"""
import argparse, bisect, csv, json, os, time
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

    def dominado(self, a, b):  # existe p com p1<=a e p2<=b ?
        k = bisect.bisect_right(self.f1, a) - 1
        return k >= 0 and self.f2[k] <= b

    def inserir(self, a, b, s):
        if self.dominado(a, b):
            return False
        k = bisect.bisect_left(self.f1, a)
        # remove os que passam a ser dominados (f1>=a e f2>=b), a partir de k
        j = k
        while j < len(self.f1) and self.f2[j] >= b:
            j += 1
        del self.f1[k:j]; del self.f2[k:j]; del self.sol[k:j]
        self.f1.insert(k, a); self.f2.insert(k, b); self.sol.insert(k, s)
        return True


def trabalho(args):
    blocos, = args
    C, G = carregar()
    n, F = C.shape
    fr = Frente()
    npares = 0; nexp = 0
    for a in blocos:
        for b in range(a, F):
            npares += 1
            ca, cb, ga, gb = C[:, a], C[:, b], G[:, a], G[:, b]
            mc = np.minimum(ca, cb); mg = np.minimum(ga, gb)
            # ideal do restante a partir do insumo i
            rc = np.r_[np.cumsum(mc[::-1])[::-1], 0]; rg = np.r_[np.cumsum(mg[::-1])[::-1], 0]
            if fr.dominado(int(rc[0]), int(rg[0])):
                continue
            nexp += 1
            parc = [(0, 0, 0)]  # (f1, f2, mascara de escolha: bit i = 1 -> b)
            for i in range(n):
                opts = [(int(ca[i]), int(ga[i]), 0)]
                if b != a:
                    if cb[i] <= ca[i] and gb[i] <= ga[i]:
                        opts = [(int(cb[i]), int(gb[i]), 1)]
                    elif not (ca[i] <= cb[i] and ga[i] <= gb[i]):
                        opts.append((int(cb[i]), int(gb[i]), 1))
                novo = []
                r1, r2 = int(rc[i + 1]), int(rg[i + 1])
                for (p1, p2, m) in parc:
                    for (o1, o2, bit) in opts:
                        q1, q2 = p1 + o1, p2 + o2
                        if fr.dominado(q1 + r1, q2 + r2):
                            continue
                        novo.append((q1, q2, m | (bit << i)))
                if not novo:
                    break
                novo.sort()
                filt, melhor = [], None
                for t in novo:
                    if melhor is None or t[1] < melhor:
                        filt.append(t); melhor = t[1]
                parc = filt
            else:
                for (p1, p2, m) in parc:
                    esc = [(b if (m >> i) & 1 else a) + 1 for i in range(n)]
                    fr.inserir(p1, p2, esc)
    return {'f1': fr.f1, 'f2': fr.f2, 'sol': fr.sol, 'npares': npares, 'nexp': nexp}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--out', required=True)
    ap.add_argument('--workers', type=int, default=12)
    a = ap.parse_args()
    out = os.path.join(AQUI, a.out); os.makedirs(out, exist_ok=True)
    C, G = carregar(); n, F = C.shape
    t0 = time.time()
    # distribui os 'a' de forma balanceada (o numero de pares por 'a' decresce)
    grupos = [[] for _ in range(a.workers * 4)]
    for k, x in enumerate(list(range(F))):
        g = k % (2 * len(grupos)); g = g if g < len(grupos) else 2 * len(grupos) - 1 - g
        grupos[g].append(x)
    from multiprocessing import Pool
    fr = Frente(); tot_p = 0; tot_e = 0
    with Pool(a.workers) as pool:
        for r in pool.imap_unordered(trabalho, [(g,) for g in grupos]):
            tot_p += r['npares']; tot_e += r['nexp']
            for x, y, s in zip(r['f1'], r['f2'], r['sol']):
                fr.inserir(x, y, s)
    with open(os.path.join(out, 'frente_exata_K2_enum.csv'), 'w', newline='', encoding='utf-8') as fh:
        w = csv.writer(fh)
        w.writerow(['custo', 'gwp', 'n_fornecedores'] + [f'x{i+1}' for i in range(n)])
        for x, y, s in zip(fr.f1, fr.f2, fr.sol):
            w.writerow([f'{x/1e6:.6f}', f'{y/1e9:.9f}', len(set(s))] + s)
    res = {'n_pontos': len(fr.f1), 'pares': tot_p, 'pares_expandidos': tot_e, 'segundos': time.time() - t0}
    json.dump(res, open(os.path.join(out, 'resumo_K2_enum.json'), 'w'), indent=1)
    print(res, flush=True)


if __name__ == '__main__':
    main()
