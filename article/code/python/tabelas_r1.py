"""Tabelas LaTeX da revisao R1 a partir das saidas de metricas_r1, estatistica_r1, fatorial_r1,
deterministicos_r1 e das frentes exatas. Cada tabela vai para um arquivo .tex em
--out (o texto do artigo recebe o conteudo depois). Tabelas cujos dados ainda nao existem sao
puladas com aviso.

Uso: python tabelas_r1.py --base <pasta da analise> [--exato <pasta das frentes exatas>] --out <pasta>
  --exato accepts the package layout (<folder>/frente_exata_K{K}.csv; default
  article/exact/fronts) or the original one (<folder>/out_K{K}/frente_exata_K{K}.csv); the front
  of K = 1 is ignored.
  <base>/metricas_execucoes.csv, <base>/estat/, <base>/fatorial/, <base>/det/
"""
import argparse
import csv
import json
from pathlib import Path

import numpy as np
import pandas as pd

EXATO_PADRAO = Path(__file__).resolve().parents[3] / "article" / "exact" / "fronts"  # package default
ALG = [("est:MO_MCSHADE", "MO-MC-SHADE"), ("est:MO_MCDE", "MO-MCDE"), ("abl:GDE3", "GDE3"),
       ("comp:MOSHADE", "MO-SHADE"), ("comp:MOSADE", "MOSaDE"), ("comp:MOEADDE", "MOEA/D-DE"),
       ("est:MOEAD_AV", "MOEA/D"), ("est:NSGA2", "NSGA-II"), ("comp:SPEA2", "SPEA2"),
       ("comp:SMSEMOA", "SMS-EMOA"), ("comp:MOPSO_C", "MOPSO")]
KS = [2, 5, 13]


def num(x, d=4):
    return "--" if x is None or (isinstance(x, float) and np.isnan(x)) else f"{x:.{d}f}"


def sci_p(p):
    if p is None or np.isnan(p):
        return "--"
    if p >= 0.001:
        return f"{p:.3f}"
    e = int(np.floor(np.log10(p)))
    return f"${p / 10**e:.1f}\\times10^{{{e}}}$"


def milhar(n):
    return f"{int(n):,}"


def ler_estat(base, fam, K, met):
    f = base / "estat" / f"{fam}_K{K}_{met}.csv"
    return pd.read_csv(f) if f.exists() else None


def ler_contr(base, fam, K, met):
    f = base / "estat" / f"{fam}_K{K}_{met}_contrastes.csv"
    return pd.read_csv(f) if f.exists() else None


# ------------------------------------------------------------------ comparacao principal
def tab_comparacao(base, out):
    resumo = pd.read_csv(base / "estat" / "resumo_testes.csv")
    linhas = {c: [] for c, _ in ALG}
    rodape = []
    for K in KS:
        th, ti = ler_estat(base, "principal", K, "HV"), ler_estat(base, "principal", K, "IGDp")
        if th is None or ti is None:
            for c, _ in ALG:
                linhas[c] += ["--"] * 3
            rodape.append("--")
            continue
        th = th.set_index("config"); ti = ti.set_index("config")
        best_hv = th.mediana.max(); best_ig = ti.mediana.min()
        for c, _ in ALG:
            if c not in th.index:
                linhas[c] += ["--"] * 3
                continue
            h, g = th.loc[c], ti.loc[c]
            sh = num(h.mediana, 4)
            sg = num(1e3 * g.mediana, 3)
            if round(h.mediana, 4) == round(best_hv, 4):
                sh = f"\\textbf{{{sh}}}"
            if round(1e3 * g.mediana, 3) == round(1e3 * best_ig, 3):
                sg = f"\\textbf{{{sg}}}"
            if h.controle or (h.p_wilcoxon_holm >= 0.05):
                sh += "$^{\\dagger}$"
            if g.controle or (g.p_wilcoxon_holm >= 0.05):
                sg += "$^{\\dagger}$"
            linhas[c] += [sh, sg, num(h.posto_medio, 2)]
        r = resumo[(resumo.familia == "principal") & (resumo.K == K) & (resumo.metrica == "HV")]
        rodape.append(sci_p(float(r.friedman_p.iloc[0])) if len(r) else "--")
    L = ["\\begin{table*}[!t]", "\\centering",
         "\\caption{\\textbf{Repeated-run comparison of the eleven algorithms (30 paired runs per $K$)}}",
         "\\label{tab:comparison}", "\\footnotesize", "\\setlength{\\tabcolsep}{4pt}",
         "\\begin{tabular}{l" + "ccc" * len(KS) + "}", "\\toprule",
         " & " + " & ".join(f"\\multicolumn{{3}}{{c}}{{$K = {K}$}}" for K in KS) + "\\\\",
         " ".join(f"\\cmidrule(lr){{{2 + 3 * i}-{4 + 3 * i}}}" for i in range(len(KS))),
         "Algorithm & " + " & ".join(["HV & IGD$^{+}$ & $\\bar R_{\\mathrm{HV}}$"] * len(KS)) + "\\\\", "\\midrule"]
    for c, nome in ALG:
        L.append(nome + " & " + " & ".join(linhas[c]) + "\\\\")
    L += ["\\midrule", "Friedman $p$ (HV) & " + " & ".join(f"\\multicolumn{{3}}{{c}}{{{p}}}" for p in rodape) + "\\\\",
          "\\bottomrule", "\\end{tabular}", "\\\\[2pt]",
          "\\parbox{\\textwidth}{\\footnotesize HV: median ratio to the hypervolume of the exact front of the same $K$; "
          "IGD$^{+}$: median, $\\times 10^{3}$; $\\bar R_{\\mathrm{HV}}$: mean Friedman rank on HV (1 is best). "
          "Bold: numerically best median. $^{\\dagger}$: best-ranked configuration, or not significantly different from it "
          "(two-sided paired Wilcoxon test, Holm correction, $\\alpha = 0.05$).}",
          "\\end{table*}"]
    (out / "tab_comparison.tex").write_text("\n".join(L) + "\n", encoding="utf-8")


# ------------------------------------------------------------------ apendice: testes completos
MET_NOME = {"HV": ("HV", 1.0, 4), "IGDp": ("IGD$^{+}$ ($\\times 10^{3}$)", 1e3, 3), "IGD": ("IGD ($\\times 10^{3}$)", 1e3, 3)}


def tab_estatistica_completa(base, out):
    """Uma tabela por indicador: mediana, posto medio, A12 contra o controle, p de Wilcoxon-Holm e p do
    teste z de postos com Holm, para cada algoritmo e K; Nemenyi indicado no posto medio."""
    resumo = pd.read_csv(base / "estat" / "resumo_testes.csv")
    for met, (titulo, esc, dec) in MET_NOME.items():
        cel = {c: [] for c, _ in ALG}
        rod_f, rod_cd = [], []
        for K in KS:
            t = ler_estat(base, "principal", K, met)
            if t is None:
                for c, _ in ALG:
                    cel[c] += ["--"] * 5
                rod_f.append("--"); rod_cd.append("--")
                continue
            t = t.set_index("config")
            for c, _ in ALG:
                if c not in t.index:
                    cel[c] += ["--"] * 5
                    continue
                r = t.loc[c]
                rk = num(r.posto_medio, 2) + ("$^{\\ast}$" if bool(r.nemenyi_distinto) else "")
                if bool(r.controle):
                    cel[c] += [num(esc * r.mediana, dec), rk, "--", "--", "--"]
                else:
                    cel[c] += [num(esc * r.mediana, dec), rk, num(r.a12_controle, 2),
                               sci_p(float(r.p_wilcoxon_holm)), sci_p(float(r.p_holm_postos))]
            rr = resumo[(resumo.familia == "principal") & (resumo.K == K) & (resumo.metrica == met)]
            rod_f.append(sci_p(float(rr.friedman_p.iloc[0])) if len(rr) else "--")
            rod_cd.append(num(float(rr.cd_nemenyi.iloc[0]), 2) if len(rr) else "--")
        lab = {"HV": "tab:full-hv", "IGDp": "tab:full-igdp", "IGD": "tab:full-igd"}[met]
        L = ["\\begin{table*}[!t]", "\\centering",
             f"\\caption{{\\textbf{{Detailed test results of the eleven algorithms on {titulo.split(' (')[0]}}}}}",
             f"\\label{{{lab}}}", "\\scriptsize", "\\setlength{\\tabcolsep}{2.2pt}",
             "\\begin{tabular}{l" + "rrrrr" * len(KS) + "}", "\\toprule",
             " & " + " & ".join(f"\\multicolumn{{5}}{{c}}{{$K = {K}$}}" for K in KS) + "\\\\",
             " ".join(f"\\cmidrule(lr){{{2 + 5 * i}-{6 + 5 * i}}}" for i in range(len(KS))),
             "Algorithm & " + " & ".join(["Median & $\\bar R$ & $A_{12}$ & $p_{W}$ & $p_{z}$"] * len(KS)) + "\\\\",
             "\\midrule"]
        for c, nome in ALG:
            L.append(nome + " & " + " & ".join(cel[c]) + "\\\\")
        L += ["\\midrule",
              "Friedman $p$ & " + " & ".join(f"\\multicolumn{{5}}{{c}}{{{p}}}" for p in rod_f) + "\\\\",
              "Nemenyi CD & " + " & ".join(f"\\multicolumn{{5}}{{c}}{{{c}}}" for c in rod_cd) + "\\\\",
              "\\bottomrule", "\\end{tabular}", "\\\\[2pt]",
              "\\parbox{\\textwidth}{\\footnotesize Median: median over 30 runs" +
              ("" if met == "HV" else ", $\\times 10^{3}$") +
              ". $\\bar R$: mean rank (1 is best); $^{\\ast}$: rank differs from that of the best-ranked algorithm "
              "by more than the Nemenyi critical difference. $A_{12}$: probability that the best-ranked algorithm "
              "attains a better value than the algorithm of the row (ties count one half). $p_{W}$: two-sided paired "
              "Wilcoxon test against the best-ranked algorithm; $p_{z}$: rank-based $z$-test against it; both with "
              "Holm correction over the ten comparisons. Dashes in a row: best-ranked algorithm.}",
              "\\end{table*}"]
        (out / f"{lab.split(':')[1]}.tex").write_text("\n".join(L) + "\n", encoding="utf-8")


def tab_descritiva(base, out):
    """Mediana de GD, pureza, cobertura e numero de pontos devolvidos, por algoritmo e K."""
    f = base / "metricas_execucoes.csv"
    if not f.exists():
        print("[pulada] descritiva")
        return
    m = pd.read_csv(f)
    m["chave"] = m.fonte + ":" + m.config
    L = ["\\begin{table*}[!t]", "\\centering",
         "\\caption{\\textbf{Descriptive indicators of the eleven algorithms (medians over 30 runs)}}",
         "\\label{tab:descriptive}", "\\footnotesize", "\\setlength{\\tabcolsep}{3pt}",
         "\\begin{tabular}{l" + "rrrr" * len(KS) + "}", "\\toprule",
         " & " + " & ".join(f"\\multicolumn{{4}}{{c}}{{$K = {K}$}}" for K in KS) + "\\\\",
         " ".join(f"\\cmidrule(lr){{{2 + 4 * i}-{5 + 4 * i}}}" for i in range(len(KS))),
         "Algorithm & " + " & ".join(["$|A|$ & GD & Purity & Coverage"] * len(KS)) + "\\\\", "\\midrule"]
    for c, nome in ALG:
        cel = []
        for K in KS:
            s = m[(m.chave == c) & (m.K == K)]
            if s.empty:
                cel += ["--"] * 4
                continue
            cel += [f"{s.N.median():.0f}", num(1e3 * s.GD.median(), 2), f"{100 * s.pureza.median():.1f}\\%",
                    f"{100 * s.cobertura.median():.1f}\\%"]
        L.append(nome + " & " + " & ".join(cel) + "\\\\")
    L += ["\\bottomrule", "\\end{tabular}", "\\\\[2pt]",
          "\\parbox{\\textwidth}{\\footnotesize $|A|$: distinct nondominated points returned. GD $\\times 10^{3}$. "
          "Purity: fraction of the returned points that belong to the exact front; coverage: fraction of the exact "
          "front that is returned.}", "\\end{table*}"]
    (out / "tab_descriptive.tex").write_text("\n".join(L) + "\n", encoding="utf-8")


# ------------------------------------------------------------------ contrastes planejados
def celula_contraste(r, escala=1e3):
    d = escala * r.mediana_para - escala * r.mediana_de
    txt = "0.00" if round(d, 2) == 0 else f"{d:+.2f}".replace("-", "\\textminus{}")
    s = txt + f" ({r.a12_para:.2f})"
    if r.p_holm < 0.05:
        s = f"\\textbf{{{s}}}"
    return s


def rotulo_contraste(nome):
    """'MO-MC-SHADE M 1->2' -> 'MO-MC-SHADE, $M$: 1 $\\to$ 2'; 'A -> B M=1' -> 'A $\\to$ B ($M = 1$)'."""
    import re
    s = re.sub(r" M (\d+)->(\d+)", r", $M$: \1 $\\to$ \2", nome)
    s = re.sub(r" M=(\d+)", r" ($M = \1$)", s)
    return s.replace("->", "$\\to$")


def tab_contrastes(base, out, fam, label, titulo, rotulos=None, Ks=KS, nota=""):
    blocos = {}
    for K in Ks:
        for met in ("HV", "IGDp"):
            c = ler_contr(base, fam, K, met)
            if c is None or c.empty:
                continue
            for _, r in c.iterrows():
                blocos.setdefault(r.contraste, {})[(K, met)] = r
    if not blocos:
        print(f"[pulada] {label}: sem contrastes")
        return
    L = ["\\begin{table*}[!t]", "\\centering", f"\\caption{{\\textbf{{{titulo}}}}}", f"\\label{{{label}}}",
         "\\footnotesize", "\\setlength{\\tabcolsep}{4pt}",
         "\\begin{tabular}{l" + "cc" * len(Ks) + "}", "\\toprule",
         " & " + " & ".join(f"\\multicolumn{{2}}{{c}}{{$K = {K}$}}" for K in Ks) + "\\\\",
         " ".join(f"\\cmidrule(lr){{{2 + 2 * i}-{3 + 2 * i}}}" for i in range(len(Ks))),
         "Contrast & " + " & ".join(["$\\Delta$HV & $\\Delta$IGD$^{+}$"] * len(Ks)) + "\\\\", "\\midrule"]
    for nome, d in blocos.items():
        cel = []
        for K in Ks:
            for met in ("HV", "IGDp"):
                cel.append(celula_contraste(d[(K, met)]) if (K, met) in d else "--")
        L.append((rotulos or {}).get(nome, rotulo_contraste(nome)) + " & " + " & ".join(cel) + "\\\\")
    L += ["\\bottomrule", "\\end{tabular}", "\\\\[2pt]",
          "\\parbox{\\textwidth}{\\footnotesize Difference between the medians of the modified and the reference "
          "configuration, $\\times 10^{3}$ (positive $\\Delta$HV and negative $\\Delta$IGD$^{+}$ are improvements), with "
          "$A_{12}$ of the modified configuration in parentheses. Bold: significant after Holm correction within the "
          "family (two-sided paired Wilcoxon test, $\\alpha = 0.05$)." + nota + "}", "\\end{table*}"]
    (out / f"{label.split(':')[1]}.tex").write_text("\n".join(L) + "\n", encoding="utf-8")


# ------------------------------------------------------------------ fatorial
def tab_fatorial(base, out):
    f = base / "fatorial" / "fatorial_efeitos_principais.csv"
    if not f.exists():
        print("[pulada] fatorial")
        return
    try:
        ef = pd.read_csv(f)
    except pd.errors.EmptyDataError:
        ef = pd.DataFrame()
    if ef.empty:
        print("[pulada] fatorial vazio")
        return
    chaves = ef[["fator", "de", "para"]].drop_duplicates().values.tolist()
    Ks = KS
    nivel = {"rand/1": "rand/1", "current-to-pbest/1": "current-to-$p$best/1", "fixed": "fixed",
             "dithered": "dithered", "success-history memory": "memory", "clipping": "clipping",
             "midpoint": "midpoint"}
    # celulas: agrupadas pelo controle de F e Cr, o fator que domina
    CEL = [("rand1", "ctpb"), ("fixed", "dither", "shade"), ("clip", "mid")]
    ROTC = {"rand1": "rand/1", "ctpb": "current-to-$p$best/1", "fixed": "fixed", "dither": "dithered",
            "shade": "memory", "clip": "clipping", "mid": "midpoint"}
    EQUIV = {("rand1", "fixed", "clip"): "$^{a}$", ("rand1", "dither", "clip"): "$^{b}$",
             ("ctpb", "shade", "mid"): "$^{c}$"}
    ORIG = {("rand1", "dither", "clip"): "abl:MO_MCDE_M1", ("ctpb", "shade", "mid"): "abl:MO_MCSHADE_M1"}
    est = {}
    for K in Ks:
        for met in ("HV", "IGDp"):
            t = ler_estat(base, "fatorial", K, met)
            if t is not None:
                est[(K, met)] = t.set_index("config")
    resumo = pd.read_csv(base / "estat" / "resumo_testes.csv") if (base / "estat" / "resumo_testes.csv").exists() else None
    L = ["\\begin{table*}[!t]", "\\centering",
         "\\caption{\\textbf{Factorial design with a single child ($M = 1$): cells and main effects (30 paired runs per $K$)}}",
         "\\label{tab:factorial}", "\\footnotesize", "\\setlength{\\tabcolsep}{3pt}",
         "\\begin{tabular}{lll" + "ccc" * len(Ks) + "}", "\\toprule",
         " & & & " + " & ".join(f"\\multicolumn{{3}}{{c}}{{$K = {K}$}}" for K in Ks) + "\\\\",
         " ".join(f"\\cmidrule(lr){{{4 + 3 * i}-{6 + 3 * i}}}" for i in range(len(Ks))),
         "Mutation & $F$, $Cr$ & Bounds & " + " & ".join(["HV & IGD$^{+}$ & $\\bar R_{\\mathrm{HV}}$"] * len(Ks))
         + "\\\\", "\\midrule"]
    for c in CEL[1]:
        for m in CEL[0]:
            for b in CEL[2]:
                chave_c = ORIG.get((m, c, b), f"fat:FAT_{m}_{c}_{b}_M1")
                cel = []
                for K in Ks:
                    th, ti = est.get((K, "HV")), est.get((K, "IGDp"))
                    if th is None or ti is None or chave_c not in th.index or chave_c not in ti.index:
                        cel += ["--"] * 3
                        continue
                    h, g = th.loc[chave_c], ti.loc[chave_c]
                    sh, sg = num(h.mediana, 4), num(1e3 * g.mediana, 3)
                    if round(h.mediana, 4) == round(th.mediana.max(), 4):
                        sh = f"\\textbf{{{sh}}}"
                    if round(1e3 * g.mediana, 3) == round(1e3 * ti.mediana.min(), 3):
                        sg = f"\\textbf{{{sg}}}"
                    if h.controle or h.p_wilcoxon_holm >= 0.05:
                        sh += "$^{\\dagger}$"
                    if g.controle or g.p_wilcoxon_holm >= 0.05:
                        sg += "$^{\\dagger}$"
                    cel += [sh, sg, num(h.posto_medio, 2)]
                L.append(f"{ROTC[m]} & {ROTC[c]} & {ROTC[b]}{EQUIV.get((m, c, b), '')} & " + " & ".join(cel) + "\\\\")
        L.append("\\midrule" if c != CEL[1][-1] else "\\midrule")
    if resumo is not None:
        fr = []
        for K in Ks:
            r = resumo[(resumo.familia == "fatorial") & (resumo.K == K) & (resumo.metrica == "HV")]
            ok = len(r) and int(r.k.iloc[0]) == 12
            fr.append(sci_p(float(r.friedman_p.iloc[0])) if ok else "--")
        L.append("\\multicolumn{3}{l}{Friedman $p$ (HV)} & " + " & ".join(f"\\multicolumn{{3}}{{c}}{{{p}}}" for p in fr)
                 + "\\\\")
        L.append("\\midrule")
    L.append("\\multicolumn{3}{l}{\\emph{Main effect}} & " + " & ".join(["$\\Delta$HV & $\\Delta$IGD$^{+}$ &"] * len(Ks))
             + "\\\\")
    for fat, de, para in chaves:
        cel = []
        for K in Ks:
            for met in ("HV", "IGDp"):
                r = ef[(ef.fator == fat) & (ef.de == de) & (ef.para == para) & (ef.K == K) & (ef.metrica == met)]
                if r.empty:
                    cel.append("--")
                    continue
                r = r.iloc[0]
                s = f"{1e3 * r.delta_mediana:+.2f}".replace("-", "\\textminus{}") + f" ({r.a12_para:.2f})"
                cel.append(f"\\textbf{{{s}}}" if r.p_holm < 0.05 else s)
            cel.append("")
        L.append(f"\\multicolumn{{3}}{{l}}{{{fat}: {nivel[de]} $\\to$ {nivel[para]}}} & " + " & ".join(cel) + "\\\\")
    L += ["\\bottomrule", "\\end{tabular}", "\\\\[2pt]",
          "\\parbox{\\textwidth}{\\footnotesize Cells: HV, median ratio to the hypervolume of the exact front of the same "
          "$K$; IGD$^{+}$, median, $\\times 10^{3}$; $\\bar R_{\\mathrm{HV}}$, mean Friedman rank on HV among the 12 cells. "
          "Bold: numerically best median. $^{\\dagger}$: best-ranked cell, or not significantly different from it "
          "(two-sided paired Wilcoxon test, Holm correction, $\\alpha = 0.05$). $^{a}$GDE3; $^{b}$MO-MCDE with $M = 1$; "
          "$^{c}$MO-MC-SHADE with $M = 1$. Main effects: median over the 30 seeds of the per-seed difference between "
          "the mean of the cells at the new level and the mean of the cells at the reference level, $\\times 10^{3}$ "
          "(positive $\\Delta$HV and negative $\\Delta$IGD$^{+}$ are improvements), with $A_{12}$ of the new level in "
          "parentheses; bold: significant after Holm correction over the five main effects of each $K$ and indicator.}",
          "\\end{table*}"]
    (out / "tab_factorial.tex").write_text("\n".join(L) + "\n", encoding="utf-8")


# ------------------------------------------------------------------ frentes exatas
def hv_rel_irrestrita(P, P13, ref=1.1):
    lo = P13.min(0); rg = P13.max(0) - lo
    def hv(Q):
        Z = (Q - lo) / rg
        Z = Z[(Z[:, 0] < ref) & (Z[:, 1] < ref)]
        Z = Z[np.lexsort((Z[:, 1], Z[:, 0]))]
        k, b = [], np.inf
        for i, (_, g) in enumerate(Z):
            if g < b - 1e-12:
                k.append(i); b = g
        Z = Z[k]
        y = np.r_[ref, Z[:-1, 1]]
        return float(np.sum((ref - Z[:, 0]) * (y - Z[:, 1])))
    return hv(P) / hv(P13)


def suportados(P):
    P = P[np.lexsort((P[:, 1], P[:, 0]))]
    H = []
    for p in P:
        while len(H) >= 2 and ((H[-1][0] - H[-2][0]) * (p[1] - H[-2][1]) - (H[-1][1] - H[-2][1]) * (p[0] - H[-2][0])) <= 0:
            H.pop()
        H.append(p)
    H = np.array(H)
    # mantem a cadeia inferior-esquerda (f2 decrescente)
    k = [0]
    for i in range(1, len(H)):
        if H[i, 1] < H[k[-1], 1]:
            k.append(i)
    return H[k]


def tab_exatas(exato, out, metodos, tempos):
    fr = {}
    arqs = sorted(Path(exato).glob("frente_exata_K*.csv")) or sorted(Path(exato).glob("out_K*/frente_exata_K*.csv"))
    for d in arqs:
        K = int(d.stem.split("_K")[1])
        if K == 1:
            continue
        with open(d, newline="") as fh:
            fr[K] = np.array([[float(r["custo"]), float(r["gwp"])] for r in csv.DictReader(fh)])
    if 13 not in fr:
        print("[pulada] exatas: falta K=13")
        return
    L = ["\\begin{table}[!t]", "\\centering",
         "\\caption{\\textbf{Exact Pareto fronts and the cost of consolidation}}", "\\label{tab:exact}",
         "\\footnotesize", "\\setlength{\\tabcolsep}{3.5pt}", "\\begin{tabular}{rrrrrrrr}", "\\toprule",
         "$K$ & Points & Supp. & Min. cost & $\\Delta$ (\\%) & Min. GWP & $\\Delta$ (\\%) & HV$_{13}$\\\\",
         "\\midrule"]
    linhas = []
    c13, g13 = fr[13][:, 0].min(), fr[13][:, 1].min()
    for K in sorted(fr, reverse=True):
        P = fr[K]
        linhas.append(dict(K=K, pontos=len(P), suportados=len(suportados(P)), hv13=hv_rel_irrestrita(P, fr[13]),
                           cmin=P[:, 0].min(), cmax=P[:, 0].max(), gmin=P[:, 1].min(), gmax=P[:, 1].max(),
                           d_cmin=100 * (P[:, 0].min() / c13 - 1), d_gmin=100 * (P[:, 1].min() / g13 - 1)))
        l = linhas[-1]
        dc = "--" if K == 13 else f"{l['d_cmin']:.2f}"
        dg = "--" if K == 13 else f"{l['d_gmin']:.2f}"
        L.append(f"{K} & {milhar(l['pontos'])} & {l['suportados']} & {l['cmin']:.2f} & {dc} & "
                 f"{l['gmin']:.4f} & {dg} & {l['hv13']:.4f}\\\\")
    L += ["\\bottomrule", "\\end{tabular}", "\\\\[2pt]",
          "\\parbox{\\columnwidth}{\\footnotesize Supp.: supported points (lower convex hull). Cost in currency units "
          "and GWP in kg CO$_2$-eq per kg of REO; $\\Delta$: increase of the minimum over $K = 13$. HV$_{13}$: "
          "hypervolume of the front in the normalization of the unconstrained front ($K = 13$), relative to that "
          "front. All fronts were obtained by~\\eqref{eq:dp}; for $K = 13$ the front coincides with that "
          "of~\\eqref{eq:minkowski}.}", "\\end{table}"]
    (out / "tab_exact.tex").write_text("\n".join(L) + "\n", encoding="utf-8")
    pd.DataFrame(linhas).to_csv(out / "exatas_resumo.csv", index=False)


# ------------------------------------------------------------------ deterministicos
DET = [("MILP", "Weighted-sum MILP"), ("AHP", "AHP-type rule"), ("PROMETHEE", "PROMETHEE-type rule"),
       ("ELECTRE", "ELECTRE-type rule"), ("Lexicografico", "Lexicographic local search"),
       ("MO-SMAC-PE", "MO-SMAC-PE")]


# O CSV do MO-SMAC traz 0,5 s em todas as linhas (campo sem medicao). O tempo de parede de cada
# execucao (soma dos intervalos entre avaliacoes consecutivas, do registro da execucao) e o da
# primeira versao do artigo.
# Derived by smac_tempo.py from results/mosmac_5000/{base5000,k5_5000}/runhistory.json
# (74,251.2 s and 74,163.6 s).
TEMPO_SMAC = {13: 74251.0, 5: 74164.0}


def tab_deterministicos(base, out):
    f = base / "det" / "deterministicos.csv"
    if not f.exists():
        print("[pulada] deterministicos")
        return
    d = pd.read_csv(f)
    for K, t in TEMPO_SMAC.items():
        d.loc[(d.K == K) & (d.tecnica == "MO-SMAC-PE"), "tempo_s"] = t
    Ks = sorted(d.K.unique(), reverse=True)
    L = ["\\begin{table*}[!t]", "\\centering", "\\caption{\\textbf{Deterministic baselines and MO-SMAC-PE (single runs)}}",
         "\\label{tab:deterministic}", "\\footnotesize", "\\setlength{\\tabcolsep}{4pt}",
         "\\begin{tabular}{l" + "rcccr" * len(Ks) + "}", "\\toprule",
         " & " + " & ".join(f"\\multicolumn{{5}}{{c}}{{$K = {K}$}}" for K in Ks) + "\\\\",
         " ".join(f"\\cmidrule(lr){{{2 + 5 * i}-{6 + 5 * i}}}" for i in range(len(Ks))),
         "Method & " + " & ".join(["$N$ & HV & IGD$^{+}$ & Purity & Time (s)"] * len(Ks)) + "\\\\", "\\midrule"]
    for t, nome in DET:
        cel = []
        for K in Ks:
            r = d[(d.K == K) & (d.tecnica == t)]
            if r.empty:
                cel += ["--"] * 5
                continue
            r = r.iloc[0]
            tempo = f"{r.tempo_s:,.0f}" if r.tempo_s >= 1000 else num(r.tempo_s, 1)
            cel += [str(int(r.N)), num(r.HV, 4), num(1e3 * r.IGDp, 2), f"{100 * r.pureza:.1f}\\%", tempo]
        L.append(nome + " & " + " & ".join(cel) + "\\\\")
    L += ["\\bottomrule", "\\end{tabular}", "\\\\[2pt]",
          "\\parbox{\\textwidth}{\\footnotesize $N$: distinct nondominated points returned. IGD$^{+}$ $\\times 10^{3}$. "
          "Purity: fraction of the returned points that belong to the exact front. Time: wall-clock time of the run.}",
          "\\end{table*}"]
    (out / "tab_deterministic.tex").write_text("\n".join(L) + "\n", encoding="utf-8")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--base", required=True)
    ap.add_argument("--exato", default=str(EXATO_PADRAO))
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    base, out = Path(a.base), Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    tab_exatas(a.exato, out, {}, {})
    tab_deterministicos(base, out)
    if (base / "estat" / "resumo_testes.csv").exists():
        tab_comparacao(base, out)
        tab_estatistica_completa(base, out)
    tab_descritiva(base, out)
    tab_fatorial(base, out)
    tab_contrastes(base, out, "controle", "tab:controls",
                   "Controls of the parameter memory (single child, midpoint correction)",
                   nota=" Frozen memory: smoothing rate $c = 0$, so that every entry keeps its initial value of 0.5. "
                        "The current-to-$p$best/1 cell with the memory is MO-MC-SHADE with $M = 1$.")
    tab_contrastes(base, out, "multifilho", "tab:multichild", "Planned contrasts of the multi-child ablation")
    rot_par = {f"{alg} -> original settings": f"{alg}: first version $\\to$ original settings"
               for alg in ("NSGA-II", "MOEA/D", "MOPSO")}
    tab_contrastes(base, out, "parametros", "tab:settings",
                   "First-version settings versus the settings of the original papers", rotulos=rot_par,
                   nota=" First version: uniform crossover and one-component resampling (NSGA-II and MOEA/D), "
                        "7 grid divisions and damped inertia (MOPSO); original settings: SBX and polynomial "
                        "mutation (NSGA-II and MOEA/D), 30 grid divisions and $w = 0.4$ (MOPSO), with real "
                        "positions rounded at evaluation.")
    rot_enc = {}
    for alg in ("MO-MC-SHADE", "MO-MCDE", "NSGA-II"):
        rot_enc[f"{alg} orig->perm"] = f"{alg}: original $\\to$ permuted"
        rot_enc[f"{alg} orig->sort"] = f"{alg}: original $\\to$ cost-sorted"
    tab_contrastes(base, out, "codificacao", "tab:encoding", "Effect of the order of the supplier labels", Ks=[5, 13],
                   rotulos=rot_enc,
                   nota=" Original: regional blocks of 125 suppliers; permuted: labels of each input permuted at "
                        "random; cost-sorted: labels of each input sorted by increasing cost. MO-MC-SHADE and "
                        "MO-MCDE with $M = 4$.")
    rot_rep = {}
    for alg in ("MO-MC-SHADE", "NSGA-II", "MO-SHADE", "MOSaDE"):
        for r in ("RW", "RG", "RR"):
            rot_rep[f"{alg} R0->{r}"] = f"{alg}: R0 $\\to$ {r}"
        rot_rep[f"{alg} Baldwin->Lamarck"] = f"{alg}: R0, Baldwinian $\\to$ Lamarckian"
    tab_contrastes(base, out, "reparo", "tab:repair", "Effect of the repair operator", Ks=[2, 5], rotulos=rot_rep,
                   nota=" RW: random weight per evaluation; RG: removal of the supplier whose removal least "
                        "increases the equal-weight sum; RR: random removal and reassignment; Lamarckian: R0 with "
                        "the repaired vector written back. MO-MC-SHADE with $M = 4$.")
    print("tabelas em", out)


if __name__ == "__main__":
    main()
