#!/usr/bin/env bash
# Recomputes, from the stored runs, every result of the article that is computed in Python:
# indicators of the 4,200 runs, statistical tests, factorial analysis, deterministic baselines,
# consolidation, timing, LaTeX tables, figures, repair/encoding diagnostics and coverage by region.
#
# Usage (Git Bash on Windows, Linux or macOS):
#   bash article/code/python/reproduzir.sh <new output folder>
# (from the repository root; the script can be called from any folder). The output folder must not
# exist. Requires the Python packages of article/code/python/requirements.txt. To choose the
# interpreter, set PYTHON to the path of a Python executable (default: python); the path may contain
# spaces. Nothing in the repository is modified. See article/README.md, Section 8, for how each
# output compares with article/results.
set -euo pipefail
if [ "$#" -ne 1 ]; then
    echo "usage: bash reproduzir.sh <new output folder>" >&2
    exit 2
fi
if [ -e "$1" ]; then
    echo "refusing to write into an existing path: $1" >&2
    exit 1
fi
mkdir -p "$1"
O="$(cd "$1" && (pwd -W 2>/dev/null || pwd))"
cd "$(dirname "${BASH_SOURCE[0]}")"
PY="${PYTHON:-python}"
export PYTHONIOENCODING=utf-8 PYTHONDONTWRITEBYTECODE=1 MPLBACKEND=Agg

R=../../..                          # repository root, relative to this folder
X=$R/article/exact/fronts           # exact fronts
RUNS=$R/article/runs                # runs of the article
EST=$R/results/estatistica_out      # runs of the first version (comparison)
ABL=$R/results/ablacao_out          # runs of the first version (multi-child ablation)
EP=$RUNS/timing/evaluation_and_parallel
paso() { echo "[$(date +%H:%M:%S)] $*"; }

paso "1/10 indicators of every run (metricas_r1.py)"
"$PY" metricas_r1.py --exato $X --fonte est=$EST --fonte abl=$ABL --fonte comp=$RUNS/comp \
    --fonte fat=$RUNS/fat --fonte rep=$RUNS/rep --fonte enc=$RUNS/enc --fonte extra=$RUNS/extra \
    --fonte cong=$RUNS/cong --fonte repx=$RUNS/repx --out "$O" > "$O/metricas.log"

paso "2/10 statistical tests (estatistica_r1.py)"
"$PY" estatistica_r1.py --metricas "$O/metricas_execucoes.csv" --familias familias_r1.json \
    --out "$O/estat" > "$O/estat.log"

paso "3/10 factorial analysis (fatorial_r1.py)"
"$PY" fatorial_r1.py --metricas "$O/metricas_execucoes.csv" --out "$O/fatorial" > "$O/fatorial.log" 2>&1

paso "4/10 deterministic baselines and supported points (deterministicos_r1.py)"
"$PY" deterministicos_r1.py --exato $X --out "$O/det" > "$O/det.log"

paso "5/10 consolidation (consolidacao_r1.py)"
"$PY" consolidacao_r1.py --extremos $R/article/exact/verification/extremos_K_v3.csv --exato $X \
    --out "$O/cons" > "$O/cons.log"

paso "6/10 timing (montar_tempo_final.py, tempo_r1.py)"
"$PY" montar_tempo_final.py --s1 $RUNS/timing/complete_runs/session1 --s2 $RUNS/timing/complete_runs/session2 \
    --out "$O/tempo_ck" > "$O/tempo_ck.log"
mkdir -p "$O/tempo"
"$PY" tempo_r1.py --aval $EP/session1/tempo_avaliacao.csv $EP/session2/tempo_avaliacao.csv \
    --paralelo $EP/session1/tempo_paralelo.csv $EP/session2/tempo_paralelo.csv \
    --ck "$O/tempo_ck" --out "$O/tempo" > "$O/tempo/log.txt"

paso "7/10 LaTeX tables (tabelas_r1.py)"
"$PY" tabelas_r1.py --base "$O" --exato $X --out "$O/tab" > "$O/tab.log"

paso "8/10 figures (figuras_r1.py)"
"$PY" figuras_r1.py --metricas "$O/metricas_execucoes.csv" --exato $X --figdir "$O/fig" --stats "$O/estat" \
    --consolidacao "$O/cons/consolidacao.csv" --tempo "$O/tempo" \
    --ck est=$EST --ck comp=$RUNS/comp --ck abl=$ABL > "$O/fig.log"

paso "9/10 repair and encoding diagnostics (diagnosticos_r1.py, faixas_reparo.py)"
for par in diag=$RUNS/diag comp=$RUNS/comp fat=$RUNS/fat fatdiag=$RUNS/fatdiag cong=$RUNS/cong \
           repx=$RUNS/repx rep=$RUNS/rep enc=$RUNS/enc; do
    n=${par%%=*}
    "$PY" diagnosticos_r1.py --fonte "$par" --out "$O/diagnostics/$n" > "$O/diagnostics_$n.log"
done
"$PY" faixas_reparo.py "$O"/diagnostics/{diag,comp,fat,fatdiag,cong,repx,rep,enc}/diagnosticos_execucoes.csv \
    > "$O/faixas_reparo.txt"

paso "10/10 coverage of the exact front by region (regioes_r1.py)"
"$PY" regioes_r1.py --exato $X --fonte est=$EST --fonte rep=$RUNS/rep --fonte comp=$RUNS/comp \
    --configs MO_MCSHADE,NSGA2,MOSHADE,MOSADE,REP_RW_MCSHADE_M4,REP_RG_MCSHADE_M4,REP_RR_MCSHADE_M4,REP_LAM_MCSHADE_M4,REP_RW_NSGA2,REP_RG_NSGA2,REP_RR_NSGA2,REP_LAM_NSGA2 \
    --Ks 2,5 --out "$O/regions/rep" > "$O/regions_rep.log"
"$PY" regioes_r1.py --exato $X --fonte est=$EST --fonte abl=$ABL --fonte comp=$RUNS/comp \
    --configs MO_MCSHADE,MO_MCDE,MOEAD_AV,NSGA2,GDE3,SPEA2,SMSEMOA,MOEADDE,MOSADE,MOSHADE,MOPSO_C \
    --Ks 2,5 --out "$O/regions/comp" > "$O/regions_comp.log"
"$PY" regioes_r1.py --exato $X --fonte repx=$RUNS/repx --out "$O/regions/repx" > "$O/regions_repx.log"

paso "done: $O"
