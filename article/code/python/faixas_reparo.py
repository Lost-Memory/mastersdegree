"""Faixas de atividade do reparo (mediana por configuracao) sobre todos os diagnosticos.
Uso: python faixas_reparo.py csv1 [csv2 ...]"""
import sys
import pandas as pd

sys.stdout.reconfigure(encoding="utf-8")
dfs = []
for a in sys.argv[1:]:
    d = pd.read_csv(a)
    d["arq"] = a
    dfs.append(d)
df = pd.concat(dfs, ignore_index=True)
df = df.drop_duplicates(subset=["config", "K", "seed"], keep="last")
lam = df["config"].str.contains("LAM|lam|Lam", regex=True)
med = df.groupby(["config", "K"]).agg(rep=("frac_reparadas", "median"), comp=("frac_comp_alter", "median"),
                                      n=("seed", "size")).reset_index()
med["lamarck"] = med["config"].str.contains("LAM|lam|Lam", regex=True)
for K in (2, 5, 13):
    m = med[(med.K == K)]
    b = m[~m.lamarck]
    print(f"K={K}: {len(b)} configs baldwinianas | rep min {b.rep.min():.4f} | comp {b.comp.min():.4f}-{b.comp.max():.4f}")
    print("   min rep:", b.loc[b.rep.idxmin(), "config"], " min comp:", b.loc[b.comp.idxmin(), "config"],
          " max comp:", b.loc[b.comp.idxmax(), "config"])
    if m.lamarck.any():
        print("   lamarck:", m[m.lamarck][["config", "rep", "comp"]].to_string(index=False))
print(sorted(med.config.unique()))
