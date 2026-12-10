"""Testes estatisticos da revisao R1 sobre metricas_execucoes.csv (metricas_r1.py).

Para cada familia de configuracoes e cada K (desenho pareado por semente):
  - Friedman (qui-quadrado) e postos medios (1 = melhor);
  - pos-teste de Holm contra o controle (melhor posto medio), estatistica z
    sobre os postos medios (Demsar, 2006);
  - diferenca critica de Nemenyi (q de Tukey/sqrt(2), alfa = 0,05);
  - Wilcoxon pareado do controle contra cada outra configuracao, com Holm, e
    tamanho de efeito A12 de Vargha-Delaney (P[controle melhor] + 0,5 P[empate]).
Gera CSVs longos em --out (the LaTeX tables are written by tabelas_r1.py).
"""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

MAIOR_MELHOR = {"HV": True, "IGD": False, "IGDp": False, "GD": False, "cobertura": True}


def holm(p):
    p = np.asarray(p, float)
    o = np.argsort(p)
    m = len(p)
    adj = np.empty(m)
    run = 0.0
    for k, i in enumerate(o):
        run = max(run, (m - k) * p[i])
        adj[i] = min(1.0, run)
    return adj


def a12(x, y, maior_melhor=True):
    x = np.asarray(x)[:, None]
    y = np.asarray(y)[None, :]
    if maior_melhor:
        return float(((x > y).mean() + 0.5 * (x == y).mean()))
    return float(((x < y).mean() + 0.5 * (x == y).mean()))


def analisar(df, nomes, metrica, alfa=0.05):
    """df: linhas (config, seed, metrica); nomes: dict config->rotulo, na ordem desejada."""
    piv = df.pivot_table(index="seed", columns="config", values=metrica, aggfunc="first")
    cols = [c for c in nomes if c in piv.columns]
    faltam = [nomes[c] for c in nomes if c not in piv.columns]
    piv = piv[cols].dropna()
    N, k = piv.shape
    if faltam or N < 30:
        print(f"[AVISO] {metrica}: familia incompleta (k={k} de {len(nomes)}, N={N}); faltam: {faltam}", flush=True)
    mm = MAIOR_MELHOR[metrica]
    X = piv.values
    R = stats.rankdata(-X if mm else X, axis=1)
    rmed = R.mean(0)
    fr = stats.friedmanchisquare(*[X[:, j] for j in range(k)]) if k > 2 else None
    se = np.sqrt(k * (k + 1) / (6.0 * N))
    q = stats.studentized_range.ppf(1 - alfa, k, np.inf) / np.sqrt(2)
    cd = q * se
    ctrl = int(np.argmin(rmed))
    z = (rmed - rmed[ctrl]) / se
    pz = 2 * stats.norm.sf(np.abs(z))
    outros = [j for j in range(k) if j != ctrl]
    pz_holm = np.full(k, np.nan)
    pz_holm[outros] = holm(pz[outros])
    pw = np.full(k, np.nan)
    for j in outros:
        d = X[:, ctrl] - X[:, j]
        pw[j] = 1.0 if np.all(d == 0) else stats.wilcoxon(X[:, ctrl], X[:, j], zero_method="wilcox").pvalue
    pw_holm = np.full(k, np.nan)
    pw_holm[outros] = holm(pw[outros])
    linhas = []
    for j, c in enumerate(cols):
        x = X[:, j]
        q1, md, q3 = np.percentile(x, [25, 50, 75])
        linhas.append(dict(config=c, rotulo=nomes[c], metrica=metrica, N=N, mediana=md, iqr=q3 - q1,
                           media=x.mean(), dp=x.std(ddof=1), posto_medio=rmed[j],
                           controle=(j == ctrl), z_vs_controle=z[j], p_holm_postos=pz_holm[j],
                           p_wilcoxon_holm=pw_holm[j],
                           a12_controle=(a12(X[:, ctrl], x, mm) if j != ctrl else np.nan),
                           nemenyi_distinto=(abs(rmed[j] - rmed[ctrl]) > cd) if j != ctrl else False))
    res = dict(N=N, k=k, friedman_chi2=(fr.statistic if fr else np.nan), friedman_p=(fr.pvalue if fr else np.nan),
               cd_nemenyi=cd, controle=nomes[cols[ctrl]], k_esperado=len(nomes), faltantes=";".join(faltam))
    return pd.DataFrame(linhas), res


def pares(df, nomes, metrica, pares_lista):
    """Contrastes planejados (a, b): Wilcoxon pareado com Holm dentro da familia."""
    piv = df.pivot_table(index="seed", columns="config", values=metrica, aggfunc="first")
    mm = MAIOR_MELHOR[metrica]
    out = []
    for a, b, rot in pares_lista:
        if a not in piv.columns or b not in piv.columns:
            print(f"[AVISO] {metrica}: contraste '{rot}' sem dados ({a} ou {b}); Holm calculado sem ele", flush=True)
            continue
        s = piv[[a, b]].dropna()
        d = s[b] - s[a]
        p = 1.0 if np.all(d == 0) else stats.wilcoxon(s[a], s[b], zero_method="wilcox").pvalue
        out.append(dict(contraste=rot, de=nomes.get(a, a), para=nomes.get(b, b), N=len(s),
                        mediana_de=s[a].median(), mediana_para=s[b].median(), delta_mediana=d.median(),
                        p=p, a12_para=a12(s[b], s[a], mm)))
    o = pd.DataFrame(out)
    if len(o):
        o["p_holm"] = holm(o["p"].values)
    return o


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--metricas", required=True)
    ap.add_argument("--familias", required=True, help="JSON com familias e contrastes")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    df = pd.read_csv(a.metricas)
    df["chave"] = df["fonte"] + ":" + df["config"]
    fam = json.loads(Path(a.familias).read_text(encoding="utf-8"))
    resumo = []
    for nome, spec in fam.items():
        nomes = dict(spec["configs"])
        for K in spec.get("K", [2, 5, 13]):
            sub = df[(df.K == K) & (df.chave.isin(nomes))].copy()
            sub["config"] = sub["chave"]
            if sub.empty:
                continue
            for met in spec.get("metricas", ["HV", "IGDp"]):
                tab, res = analisar(sub, nomes, met)
                tab.insert(0, "K", K)
                tab.insert(0, "familia", nome)
                tab.to_csv(out / f"{nome}_K{K}_{met}.csv", index=False)
                resumo.append(dict(familia=nome, K=K, metrica=met, **res))
                if spec.get("contrastes"):
                    pc = pares(sub, nomes, met, [tuple(x) for x in spec["contrastes"]])
                    pc.insert(0, "K", K)
                    pc.to_csv(out / f"{nome}_K{K}_{met}_contrastes.csv", index=False)
    pd.DataFrame(resumo).to_csv(out / "resumo_testes.csv", index=False)
    print(pd.DataFrame(resumo).to_string())


if __name__ == "__main__":
    main()
