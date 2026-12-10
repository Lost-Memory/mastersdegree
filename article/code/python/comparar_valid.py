"""Compara as frentes do grupo 'valid' do Revisao_R1 com os checkpoints publicados."""
import sys
from pathlib import Path

import numpy as np
import scipy.io as sio

# Package: python comparar_valid.py [folder]; default folder article/runs/diag (group valid,
# rodar_r1b.m), compared with results/estatistica_out of the first version.
RAIZ = Path(__file__).resolve().parents[3]  # repository root
ORIG = RAIZ / "results" / "estatistica_out"
NOVO = Path(sys.argv[1] if len(sys.argv) > 1 else RAIZ / "article" / "runs" / "diag")
MAPA = {
    "FAT_ctpb_shade_mid_M4": "MO_MCSHADE",
    "FAT_rand1_dither_clip_M4": "MO_MCDE",
    "NSGA2": "NSGA2",
    "MOEAD_AV": "MOEAD_AV",
}


def frentes(arq):
    m = sio.loadmat(arq)
    return [np.atleast_2d(np.asarray(f, dtype=float)) for f in m["fronts"].ravel()], m


ok_total = True
for novo in sorted(NOVO.glob("ck_K*_*.mat")):
    nome = novo.stem.split("_", 2)[2]
    K = int(novo.stem.split("_")[1][1:])
    if nome not in MAPA:
        continue
    orig = ORIG / f"ck_K{K}_{MAPA[nome]}.mat"
    fn, mn = frentes(novo)
    fo, _ = frentes(orig)
    seeds = mn["seeds"].ravel().astype(int)
    for k, s in enumerate(seeds):
        a = fn[k]
        b = fo[s - 1]
        igual_ordem = a.shape == b.shape and np.array_equal(a, b)
        sa = a[np.lexsort(a.T[::-1])] if a.size else a
        sb = b[np.lexsort(b.T[::-1])] if b.size else b
        igual_conj = sa.shape == sb.shape and np.array_equal(sa, sb)
        ok_total &= igual_conj
        nfe = int(mn["nfe"].ravel()[k])
        print(f"K={K:2d} {nome:26s} semente {s}: N={a.shape[0]:3d}/{b.shape[0]:3d} "
              f"identica(ordem)={igual_ordem} identica(conjunto)={igual_conj} NFE={nfe}")
print("TUDO IDENTICO" if ok_total else "HA DIFERENCAS")
