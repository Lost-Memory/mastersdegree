"""Metodos deterministicos e de execucao unica contra as frentes exatas de cada K.

Le as frentes gravadas pela execucao unica original (planilhas Fronteira_Pareto_Global*.xlsx
e CSVs do MO-SMAC), RECALCULA os objetivos a partir dos vetores de fornecedores (nao confia
nos valores gravados), confere o numero de fornecedores distintos e calcula os mesmos
indicadores de metricas_r1.py contra a frente exata do K. Tambem calcula os pontos suportados
de cada frente exata (vertices da envoltoria convexa inferior), que sao o maximo que qualquer
soma ponderada consegue recuperar.

Uso: python deterministicos_r1.py [--exato <pasta das frentes exatas>] --out <pasta>
  --exato accepts the package layout (<folder>/frente_exata_K{K}.csv; default
  article/exact/fronts) or the original one (<folder>/out_K{K}/frente_exata_K{K}.csv); the front
  of K = 1 is ignored.
Package: the spreadsheets and the MO-SMAC CSVs are read from <repository root>/results and the
data from <repository root>/data. Besides deterministicos.csv, suportados_K{K}.csv and
suportados_resumo.json, the script writes regras_K{K}.csv for K = 13 and 5: every vector returned
by the AHP-, PROMETHEE- and ELECTRE-type rules, one row per weight in weight order (columns regra,
custo, gwp, x1..x13; x 1-based). The time of the three rules is measured at run time.
"""
import argparse
import csv
import json
import re
from pathlib import Path

import numpy as np
import openpyxl

from metricas_r1 import DADOS, EXATO_PADRAO, RAIZ, Ref, carregar_exatas, hv2, ler_matriz, metricas, nd2

ORIG = RAIZ / "results"
FONTES = {
    13: [("xlsx", ORIG / "Fronteira_Pareto_Global.xlsx"), ("smac", ORIG / "Fronteira_Pareto_MOSMAC_base5000.csv")],
    5: [("xlsx", ORIG / "Fronteira_Pareto_Global_K5.xlsx"), ("smac", ORIG / "Fronteira_Pareto_MOSMAC_k5_5000.csv")],
}


def vet(s):
    return np.array([int(v) for v in re.findall(r"\d+", str(s))], dtype=int)


def ler_fonte(tipo, arq):
    """Devolve {tecnica: (lista de vetores 1-based, tempo)}."""
    out = {}
    if tipo == "xlsx":
        ws = openpyxl.load_workbook(arq, read_only=True).worksheets[0]
        linhas = list(ws.iter_rows(values_only=True))
        cab = list(linhas[0])
        ia, it, isel = cab.index("Algoritmo"), cab.index("Tempo_Total_Segundos"), cab.index("Selecao_Fornecedores")
        for r in linhas[1:]:
            if not r or r[ia] is None:
                continue
            nome = re.sub(r"\s*\(Run \d+\)\s*$", "", str(r[ia]))
            v, t = out.setdefault(nome, ([], float(r[it])))
            v.append(vet(r[isel]))
    else:
        with open(arq, newline="", encoding="utf-8-sig") as fh:
            for r in csv.DictReader(fh):
                v, t = out.setdefault(r["Algoritmo"], ([], float(r["Tempo_Total_Segundos"])))
                v.append(vet(r["Selecao_Fornecedores"]))
    return out


REGRAS = ("AHP", "PROMETHEE", "ELECTRE")


def reparo_r0(x, K, Cn, Gn):
    """Reparo R0 identico a ApplyK_R0 do MATLAB (rotulos 0-based): enquanto houver mais de K
    fornecedores distintos, retira o menos usado (empate: menor rotulo) e reatribui cada insumo
    afetado ao remanescente de menor Cn + Gn naquele insumo (empate: menor rotulo)."""
    x = np.array(x, dtype=int)
    u, cnt = np.unique(x, return_counts=True)
    while len(u) > K:
        mi = int(np.argmin(cnt))
        drop = u[mi]
        keep = np.delete(u, mi)
        ck = np.delete(cnt, mi)
        for m in np.flatnonzero(x == drop):
            bi = int(np.argmin(Cn[m, keep] + Gn[m, keep]))
            x[m] = keep[bi]
            ck[bi] += 1
        u, cnt = keep, ck
    return x


def regras_mcdm(C, G, K, W=500):
    """Regras de pontuacao do tipo AHP, PROMETHEE e ELECTRE, insumo a insumo, para W pesos de custo
    igualmente espacados em [0, 1] (Master_Optimizer_REO_V5_MC.m: RunAHP, RunPROMETHEE, RunELECTRE).
    O fornecedor de maior escore vence; empate: menor rotulo. Com K < n, o vetor passa pelo reparo R0.
    Devolve {regra: (vetores 0-based, segundos)}."""
    import time
    n, F = C.shape
    rC = np.ptp(C, 1); rC[rC == 0] = 1
    rG = np.ptp(G, 1); rG[rG == 0] = 1
    Cn = (C - C.min(1, keepdims=True)) / rC[:, None]
    Gn = (G - G.min(1, keepdims=True)) / rG[:, None]
    Cf, Gf = np.maximum(C, 1e-6), np.maximum(G, 1e-6)
    pesos = np.array([(it - 1) / max(1, W - 1) for it in range(1, W + 1)])
    out = {}
    for nome in REGRAS:
        t0 = time.perf_counter()
        # componentes por insumo que nao dependem do peso: escore = w * a_i + (1 - w) * b_i
        comp = []
        for i in range(n):
            c, g = C[i], G[i]
            if nome == "AHP":
                a, b = (1 / Cf[i]) / (1 / Cf[i]).sum(), (1 / Gf[i]) / (1 / Gf[i]).sum()
            elif nome == "PROMETHEE":
                dc = np.maximum(0, c[None, :] - c[:, None]) / max(1e-6, np.ptp(c))  # [j, k]: k mais caro que j
                dg = np.maximum(0, g[None, :] - g[:, None]) / max(1e-6, np.ptp(g))
                a, b = dc.sum(1) - dc.sum(0), dg.sum(1) - dg.sum(0)
            else:
                cc = (c[:, None] <= c[None, :]).astype(float)
                cg = (g[:, None] <= g[None, :]).astype(float)
                a, b = cc.sum(1) - cc.sum(0), cg.sum(1) - cg.sum(0)
            comp.append((a, b))
        X = []
        for w in pesos:
            x = np.array([int(np.argmax(w * a + (1 - w) * b)) for a, b in comp])
            X.append(reparo_r0(x, K, Cn, Gn) if K < n else x)
        out[nome] = (np.array(X), time.perf_counter() - t0)
    return out


def suportados(P):
    """Vertices da envoltoria convexa inferior de uma frente 2D ordenada por custo."""
    P = nd2(P)
    hull = []
    for p in P:
        while len(hull) >= 2:
            a, b = hull[-2], hull[-1]
            # remove b se ele nao estiver estritamente abaixo do segmento a-p
            if (b[0] - a[0]) * (p[1] - a[1]) - (b[1] - a[1]) * (p[0] - a[0]) <= 0:
                hull.pop()
            else:
                break
        hull.append(p)
    return np.array(hull)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--exato", default=str(EXATO_PADRAO))
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    C = ler_matriz(DADOS / "Custos.csv")
    G = ler_matriz(DADOS / "GWP.csv")
    n = C.shape[0]
    ex = carregar_exatas(a.exato)
    refs = {K: Ref(P) for K, P in ex.items()}

    linhas, sup = [], {}
    for K, ref in sorted(refs.items()):
        S = suportados(ref.P)
        sup[K] = dict(pontos_exatos=len(ref.P), suportados=len(S), hv_suportados=hv2(ref.norm(S)) / ref.hv)
        print(f"K={K:2d}: {len(ref.P)} pontos exatos, {len(S)} suportados (HV {sup[K]['hv_suportados']:.4f})")
        np.savetxt(out / f"suportados_K{K}.csv", S, delimiter=",", header="custo,gwp", comments="", fmt="%.9f")
        if K not in FONTES:
            continue
        gravadas = {}
        for tipo, arq in FONTES[K]:
            gravadas.update(ler_fonte(tipo, arq))
        # regras de pontuacao: recalculadas aqui para todo K (a planilha so as tem em K = 13)
        regras = regras_mcdm(C, G, K)
        # every vector returned by the three rules (one per weight, in weight order; x 1-based)
        with open(out / f"regras_K{K}.csv", "w", newline="", encoding="utf-8") as fh:
            wr = csv.writer(fh)
            wr.writerow(["regra", "custo", "gwp"] + [f"x{i + 1}" for i in range(n)])
            for nome in REGRAS:
                for x in regras[nome][0]:
                    wr.writerow([nome, repr(float(C[np.arange(n), x].sum())),
                                 repr(float(G[np.arange(n), x].sum()))] + [int(v) + 1 for v in x])
        for nome in REGRAS:
            if nome in gravadas:
                Xg = np.array(gravadas[nome][0]) - 1
                chave = lambda X: set(map(tuple, np.round(nd2(np.unique(
                    np.c_[C[np.arange(n), X].sum(1), G[np.arange(n), X].sum(1)], axis=0)) * [1e6, 1e9]).astype(np.int64)))
                igual = chave(regras[nome][0]) == chave(Xg)
                print(f"   [conferencia] {nome} K={K}: reimplementacao x execucao original "
                      f"{'IDENTICAS' if igual else 'DIFERENTES'}")
                if not igual:
                    raise SystemExit(f"regra {nome} difere da execucao original em K={K}")
        fontes = [(nome, regras[nome][0], regras[nome][1]) for nome in REGRAS]
        fontes += [(nome, np.array(vs) - 1, t) for nome, (vs, t) in gravadas.items() if nome not in REGRAS]
        for nome, X, t in fontes:
            obj = np.c_[C[np.arange(n), X].sum(1), G[np.arange(n), X].sum(1)]
            kmax = max(len(np.unique(x)) for x in X)
            if kmax > K:
                raise SystemExit(f"{nome} K={K}: vetor com {kmax} fornecedores")
            m = metricas(obj, ref)
            linhas.append(dict(K=K, tecnica=nome, vetores=len(X), max_fornecedores=kmax, tempo_s=t, **m))
            print(f"   {nome:28s} N={m['N']:4d} HV={m['HV']:.4f} IGD+={m['IGDp']:.4f} "
                  f"pureza={m['pureza']:.3f} Kmax={kmax} t={t:.1f}s")
    with open(out / "deterministicos.csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(linhas[0].keys()))
        w.writeheader()
        w.writerows(linhas)
    (out / "suportados_resumo.json").write_text(json.dumps(sup, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
