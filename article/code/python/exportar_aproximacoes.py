"""Export the approximation returned by every run (checkpoints ck_K{K}_{config}.mat) to CSV.gz.

One file <out>/<source>.csv.gz per --fonte, one row per point of each returned approximation, with
the columns

  config        configuration name as in the checkpoint file name (see article/configurations.csv)
  K             maximum number of distinct suppliers
  seed          seed of the run (field 'seeds'; checkpoints without it, from the first version of the
                study, hold seeds 1..30 in cell order)
  point         1-based index of the point within the approximation, in the stored order
  cost, gwp     objective values as stored in 'fronts' (Python repr of the double, no rounding)
  n_suppliers   number of distinct suppliers in x1..x13 (empty when the assignment is unavailable)
  x1..x13       supplier assigned to each input i (inputs in the row order of data/Custos.csv): the
                1-based supplier label j, i.e. the column "Fornecedor j" (the (j+1)-th column, for
                example "Fornecedor 001 (CN-NM)" for j = 1) of data/Custos.csv and data/GWP.csv
                (empty when unavailable)
  assignment    stored         x read from the field 'fenos' (decoded and repaired phenotype)
                recomputed_R0  'fenos' holds zeros for this run (MOPSO_C, MC_MOPSO_C, MOPSO_STD and
                               MOEAD_AV: the phenotype was never attached to their archive members,
                               and int16(NaN) = 0 when the checkpoint was packed); x is recomputed from
                               the stored genotype 'genos' as the evaluation does it: labels clipped
                               to 1..500 and, for K < 13, the repair R0 (a port of ApplyK_R0 in
                               Revisao_R1.m). The recomputed cost and GWP must match 'fronts' within
                               a relative tolerance of 1e-12 and use at most K suppliers, otherwise
                               the run is marked unavailable and reported
                unavailable    no genotype or phenotype stored (checkpoints of the first version)

Every run is checked: for 'stored' runs the cost and GWP recomputed from x must also match 'fronts'.
The files are deterministic (gzip header without name and with mtime 0).

Usage (from article/code/python):
  python exportar_aproximacoes.py --fonte est=../../../results/estatistica_out \
      --fonte comp=../../runs/comp [--fonte ...] --out <new folder>
Write to a new folder, not into article/runs/approximations (the published files), and compare
the result with article/runs/approximations/*.csv.gz; the full list of sources is in
article/README.md, Section 8.
"""
import argparse
import csv
import gzip
import io
import re
from pathlib import Path

import numpy as np
import scipy.io as sio

RAIZ = Path(__file__).resolve().parents[3]
TOL = 1e-12


def ler_matriz(arq):
    """Numeric part of Custos.csv / GWP.csv (rows = inputs, columns = suppliers), as Dados_Processo_REO."""
    with open(arq, newline="", encoding="utf-8-sig") as fh:
        linhas = list(csv.reader(fh))
    M = np.array([[float(v.replace(",", ".")) for v in r[1:]] for r in linhas[1:] if r and r[0].strip()])
    return M[~np.isnan(M).any(1)]


def normaliza(M):
    """Min-max per input, as Dados_Processo_REO (a zero range becomes 1)."""
    lo = M.min(1, keepdims=True)
    rg = M.max(1, keepdims=True) - lo
    rg[rg == 0] = 1
    return (M - lo) / rg


def reparo_r0(idx, K, S):
    """Port of ApplyK_R0 (Revisao_R1.m). idx: 1-based labels; S = Cn + Gn (inputs x suppliers).
    While more than K distinct suppliers are used, remove the least used one (tie: smallest label) and
    reassign each affected input to the remaining supplier with the smallest Cn + Gn on that input
    (tie: smallest label)."""
    idx = np.array(idx, dtype=np.int64)
    u, cnt = np.unique(idx, return_counts=True)
    while len(u) > K:
        mi = int(np.argmin(cnt))
        drop = u[mi]
        keep = np.delete(u, mi)
        ck = np.delete(cnt, mi)
        mats = np.flatnonzero(idx == drop)
        bi = np.argmin(S[mats][:, keep - 1], axis=1)
        idx[mats] = keep[bi]
        np.add.at(ck, bi, 1)
        u, cnt = keep, ck
    return idx


def celulas(m, campo, n):
    if campo not in m:
        return None
    v = m[campo].ravel()
    return [np.asarray(x) for x in v] if len(v) == n else None


def texto(m, campo):
    return str(np.asarray(m[campo]).ravel()[0]) if campo in m else None


def confere(X, F, C, G, K):
    """X (points x inputs, 1-based) reproduces the stored objectives F and uses at most K suppliers."""
    n = C.shape[0]
    if X.shape[0] != F.shape[0]:
        return False
    lin = np.arange(n)
    c = np.array([C[lin, x - 1].sum() for x in X])
    g = np.array([G[lin, x - 1].sum() for x in X])
    ok_c = np.abs(c - F[:, 0]) <= TOL * np.maximum(np.abs(F[:, 0]), 1e-300)
    ok_g = np.abs(g - F[:, 1]) <= TOL * np.maximum(np.abs(F[:, 1]), 1e-300)
    distintos = max((len(np.unique(x)) for x in X), default=0)
    return bool(ok_c.all() and ok_g.all() and distintos <= K)


def exporta(nome, pasta, saida, C, G, S):
    n_ins = C.shape[0]
    cont = dict(arquivos=0, execucoes=0, pontos=0, stored=0, recomputed_R0=0, unavailable=0,
                falha_reconstrucao=0, falha_stored=0, vazias=0)
    avisos = []
    destino = saida / f"{nome}.csv.gz"
    with open(destino, "wb") as bruto, \
            gzip.GzipFile(filename="", mode="wb", fileobj=bruto, mtime=0, compresslevel=9) as gz, \
            io.TextIOWrapper(gz, encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(["config", "K", "seed", "point", "cost", "gwp", "n_suppliers"]
                   + [f"x{i + 1}" for i in range(n_ins)] + ["assignment"])
        for arq in sorted(Path(pasta).glob("ck_K*_*.mat")):
            mK = re.match(r"ck_K(\d+)_(.+)$", arq.stem)
            K, cfg = int(mK.group(1)), mK.group(2)
            m = sio.loadmat(arq, squeeze_me=False)
            if "K" in m and int(np.asarray(m["K"]).ravel()[0]) != K:
                raise SystemExit(f"{arq.name}: field K differs from the file name")
            fr = [np.asarray(f, dtype=float).reshape(-1, 2) if np.size(f) else np.zeros((0, 2))
                  for f in m["fronts"].ravel()]
            nr = len(fr)
            seeds = m["seeds"].ravel().astype(int) if "seeds" in m else np.arange(1, nr + 1)
            genos, fenos = celulas(m, "genos", nr), celulas(m, "fenos", nr)
            enc, rep = texto(m, "enc"), texto(m, "repair")
            cont["arquivos"] += 1
            for r in range(nr):
                F = fr[r]
                X, tipo = None, "unavailable"
                if fenos is not None and fenos[r].size and (fenos[r] >= 1).all():
                    X = fenos[r].astype(np.int64).reshape(-1, n_ins)
                    tipo = "stored"
                    if not confere(X, F, C, G, K):
                        cont["falha_stored"] += 1
                        avisos.append(f"{arq.name} seed {seeds[r]}: stored phenotype does not reproduce 'fronts'")
                        X, tipo = None, "unavailable"
                elif genos is not None and genos[r].size and enc == "orig" and rep == "R0":
                    g = np.clip(genos[r].astype(np.int64).reshape(-1, n_ins), 1, C.shape[1])
                    X = np.array([reparo_r0(x, K, S) for x in g]) if K < n_ins else g
                    tipo = "recomputed_R0"
                    if not confere(X, F, C, G, K):
                        cont["falha_reconstrucao"] += 1
                        avisos.append(f"{arq.name} seed {seeds[r]}: recomputed assignment does not match 'fronts'")
                        X, tipo = None, "unavailable"
                elif genos is not None and genos[r].size:
                    avisos.append(f"{arq.name} seed {seeds[r]}: phenotype missing and encoding/repair "
                                  f"{enc}/{rep} not supported by the recomputation")
                cont["execucoes"] += 1
                cont[tipo] += 1
                cont["pontos"] += len(F)
                cont["vazias"] += len(F) == 0
                for p in range(len(F)):
                    if X is None:
                        xs, ns = [""] * n_ins, ""
                    else:
                        xs, ns = [int(v) for v in X[p]], len(np.unique(X[p]))
                    w.writerow([cfg, K, int(seeds[r]), p + 1, repr(float(F[p, 0])), repr(float(F[p, 1])), ns]
                               + xs + [tipo])
    return cont, avisos, destino


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--fonte", action="append", required=True, help="name=folder with ck_K*_*.mat")
    ap.add_argument("--out", required=True)
    ap.add_argument("--dados", default=str(RAIZ / "data"), help="folder with Custos.csv and GWP.csv")
    a = ap.parse_args()
    saida = Path(a.out)
    saida.mkdir(parents=True, exist_ok=True)
    C = ler_matriz(Path(a.dados) / "Custos.csv")
    G = ler_matriz(Path(a.dados) / "GWP.csv")
    S = normaliza(C) + normaliza(G)
    total_falhas = 0
    print("source,files,runs,points,empty_runs,stored,recomputed_R0,unavailable,"
          "recomputation_mismatches,stored_mismatches")
    for f in a.fonte:
        nome, pasta = f.split("=", 1)
        c, avisos, destino = exporta(nome, pasta, saida, C, G, S)
        total_falhas += c["falha_reconstrucao"] + c["falha_stored"]
        print(f"{nome},{c['arquivos']},{c['execucoes']},{c['pontos']},{c['vazias']},{c['stored']},"
              f"{c['recomputed_R0']},{c['unavailable']},{c['falha_reconstrucao']},{c['falha_stored']}")
        for av in avisos[:20]:
            print(f"  WARNING {av}")
        if len(avisos) > 20:
            print(f"  ... {len(avisos) - 20} more warnings")
    print("RECONSTRUCTION: no mismatch" if total_falhas == 0 else f"RECONSTRUCTION: {total_falhas} runs with mismatch")


if __name__ == "__main__":
    main()
