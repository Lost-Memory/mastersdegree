"""Wall-clock time and evaluation time of an MO-SMAC-PE run, derived from SMAC3's runhistory.json.

The 5,000-trial runs of MO-SMAC-PE were interrupted and resumed (overwrite=False in mosmac_reo.py),
so the column Tempo_Total_Segundos of results/Fronteira_Pareto_MOSMAC_*_5000.csv does not hold the
run time (it holds 0.50 s for base5000 and only the last resumed segment for k5_5000), and
used_walltime in optimization.json (74,343 s and 80,024 s) is 92 s and 5,860 s longer than the
wall-clock time below: it counts some time outside the intervals between recorded trials, but not
the whole pauses between sessions (133,647 s and 11,140 s). This script recovers the time actually
spent optimizing:

  wall-clock time  = sum of the gaps between consecutive trial end times (sorted) that are at most
                     --pausa seconds (default 300 s); longer gaps are pauses between sessions;
  evaluation time  = sum of the field 'time' of the trials (time spent inside the objective
                     function).

For the two runs in results/mosmac_5000 this gives 74,251 s and 74,164 s (wall-clock; Table III of
the article) and 0.44 s and 3.56 s (evaluation).

Usage (from the repository root):
  python article/code/python/smac_tempo.py results/mosmac_5000/base5000/runhistory.json \
      results/mosmac_5000/k5_5000/runhistory.json
"""
import argparse
import json
from pathlib import Path


def tempos(arq, pausa):
    d = json.loads(Path(arq).read_text(encoding="utf-8"))
    linhas = d["data"]
    fim = sorted(float(r["endtime"]) for r in linhas)
    gaps = [b - a for a, b in zip(fim, fim[1:])]
    parede = sum(g for g in gaps if g <= pausa)
    n_pausas = sum(1 for g in gaps if g > pausa)
    aval = sum(float(r["time"]) for r in linhas)
    return len(linhas), parede, n_pausas, aval


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("runhistory", nargs="+", help="runhistory.json of one or more SMAC3 runs")
    ap.add_argument("--pausa", type=float, default=300.0,
                    help="largest gap (s) between consecutive end times still counted as running (default 300)")
    a = ap.parse_args()
    print("run,trials,wall_clock_s,pauses_excluded,evaluation_s")
    for arq in a.runhistory:
        n, parede, n_pausas, aval = tempos(arq, a.pausa)
        nome = Path(arq).parent.name
        print(f"{nome},{n},{parede:.1f},{n_pausas},{aval:.3f}")


if __name__ == "__main__":
    main()
