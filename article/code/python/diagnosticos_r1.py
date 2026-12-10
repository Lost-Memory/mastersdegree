"""Diagnosticos de reparo e de codificacao (revisao R1), execucao a execucao.

Le os checkpoints ck_K{K}_{config}.mat que tem 'diags' (contadores da avaliacao instrumentada) e,
para o DE, 'traces' (componentes do mutante fora da caixa por geracao). Para cada execucao grava:
  frac_reparadas   avaliacoes cujo vetor o reparo modificou / avaliacoes
  frac_comp_alter  componentes alterados pelo reparo / (avaliacoes x n)
  frac_borda       componentes do genotipo avaliado iguais a 1 ou a F / (avaliacoes x n)
  frac_fora_mut    componentes do mutante (antes do cruzamento) fora de [1, F] / (avaliacoes apos a
                   populacao inicial x n)  [so DE]
  conc_geno_top10, conc_feno_top10  fracao das escolhas nos 10 rotulos (genotipo) ou fornecedores
                   (fenotipo) mais frequentes
  entropia_feno    entropia normalizada (0 a 1) do histograma de fornecedores apos decodificacao e reparo
  regiao_geno_1..4 fracao das escolhas do genotipo em cada bloco de 125 rotulos
Agrega tambem os histogramas por configuracao e K (soma das execucoes) em histogramas_*.csv.

Uso: python diagnosticos_r1.py --fonte nome=pasta [--fonte ...] --out pasta
"""
import argparse
import csv
import re
from pathlib import Path

import numpy as np
import scipy.io as sio

N_INS = 13
N_POP = 500


def campo(s, nome):
    v = getattr(s, nome)
    return np.asarray(v, dtype=float).ravel()


def unwrap(c):
    """Desembrulha celula/array de objeto de 1 elemento ate chegar ao mat_struct."""
    while isinstance(c, np.ndarray) and c.dtype == object:
        c = c.ravel()[0]
    return c


def conc_top(h, k=10):
    t = h.sum()
    return float(np.sort(h)[::-1][:k].sum() / t) if t > 0 else np.nan


def entropia(h):
    p = h[h > 0] / h.sum()
    return float(-(p * np.log(p)).sum() / np.log(len(h)))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fonte", action="append", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    linhas, hist = [], []
    for f in a.fonte:
        nome, pasta = f.split("=", 1)
        for arq in sorted(Path(pasta).glob("ck_K*_*.mat")):
            mK = re.match(r"ck_K(\d+)_(.+)$", arq.stem)
            K, cfg = int(mK.group(1)), mK.group(2)
            m = sio.loadmat(arq, squeeze_me=False, struct_as_record=False)
            if "diags" not in m:
                continue
            diags = m["diags"].ravel()
            traces = m["traces"].ravel() if "traces" in m else [None] * len(diags)
            seeds = m["seeds"].ravel().astype(int) if "seeds" in m else np.arange(1, len(diags) + 1)
            HG = np.zeros(500); HF = np.zeros(500); HR = np.zeros(500)
            for d, tr, s in zip(diags, traces, seeds):
                d = unwrap(d)
                nfe = float(campo(d, "nfe")[0])
                hg, hf, hr = campo(d, "hgeno"), campo(d, "hfeno"), campo(d, "hrepin")
                HG += hg; HF += hf; HR += hr
                fora = np.nan
                if tr is not None:
                    tr = unwrap(tr)
                    if hasattr(tr, "_fieldnames") and "nbndMut" in tr._fieldnames:
                        fora = float(campo(tr, "nbndMut").sum() / ((nfe - N_POP) * N_INS))
                reg = [hg[i * 125:(i + 1) * 125].sum() / hg.sum() for i in range(4)]
                linhas.append(dict(fonte=nome, config=cfg, K=K, seed=int(s), nfe=nfe,
                                   frac_reparadas=float(campo(d, "nrep")[0] / nfe),
                                   frac_comp_alter=float(campo(d, "nchg")[0] / (nfe * N_INS)),
                                   frac_borda=float(campo(d, "nbnd")[0] / (nfe * N_INS)),
                                   frac_fora_mut=fora,
                                   conc_geno_top10=conc_top(hg), conc_feno_top10=conc_top(hf),
                                   entropia_feno=entropia(hf),
                                   **{f"regiao_geno_{i+1}": float(r) for i, r in enumerate(reg)}))
            for j in range(500):
                hist.append(dict(fonte=nome, config=cfg, K=K, rotulo=j + 1, geno=HG[j], feno=HF[j], reparo_entra=HR[j]))
            print(f"{nome:6s} K={K:2d} {cfg:28s} {len(diags)} execucoes", flush=True)
    for nomearq, dados in (("diagnosticos_execucoes.csv", linhas), ("histogramas_rotulos.csv", hist)):
        with open(out / nomearq, "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(dados[0].keys()))
            w.writeheader()
            w.writerows(dados)
    print(len(linhas), "execucoes")


if __name__ == "__main__":
    main()
