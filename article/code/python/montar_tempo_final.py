"""Assemble the checkpoint set behind Table 11(b) (complete runs, wall-clock time per run).

The timing runs (group 'tempo' of Revisao_R1x.m: 11 algorithms, 5 seeds, K = 13, 5, 2) were made in
two sessions. Session 1 covers K = 13, 5 and 2; session 2 repeated K = 13 and 5. Table 11(b) uses
K = 2 from session 1 and K = 5 and 13 from session 2. This script copies those 33 checkpoints into
--out (a new or empty folder) and, with --ref, checks by MD5 that the result is identical to a
reference folder.

Usage (from the repository root):
  python article/code/python/montar_tempo_final.py \
      --s1 article/runs/timing/complete_runs/session1 \
      --s2 article/runs/timing/complete_runs/session2 --out <new folder> [--ref <folder>]
"""
import argparse
import hashlib
import re
import shutil
import sys
from pathlib import Path

K_SESSAO1 = {2}
K_SESSAO2 = {5, 13}


def md5(arq):
    return hashlib.md5(Path(arq).read_bytes()).hexdigest()


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--s1", required=True, help="checkpoints of session 1")
    ap.add_argument("--s2", required=True, help="checkpoints of session 2")
    ap.add_argument("--out", required=True)
    ap.add_argument("--ref", default=None, help="folder to compare with (MD5)")
    a = ap.parse_args()
    out = Path(a.out)
    if out.exists() and any(out.iterdir()):
        sys.exit(f"--out must be a new or empty folder: {out}")
    out.mkdir(parents=True, exist_ok=True)
    n = 0
    for pasta, Ks in ((Path(a.s1), K_SESSAO1), (Path(a.s2), K_SESSAO2)):
        for arq in sorted(pasta.glob("ck_K*_*.mat")):
            K = int(re.match(r"ck_K(\d+)_", arq.name).group(1))
            if K in Ks:
                shutil.copyfile(arq, out / arq.name)
                n += 1
    print(f"{n} checkpoints copied to {out}")
    if a.ref:
        ref = {p.name: md5(p) for p in Path(a.ref).glob("ck_K*_*.mat")}
        novo = {p.name: md5(p) for p in out.glob("ck_K*_*.mat")}
        iguais = sum(1 for k in novo if ref.get(k) == novo[k])
        ok = set(ref) == set(novo) and iguais == len(novo)
        print(f"reference: {len(ref)} files; identical: {iguais}; "
              f"{'IDENTICAL' if ok else 'DIFFERENT'}")
        if not ok:
            sys.exit(1)


if __name__ == "__main__":
    main()
