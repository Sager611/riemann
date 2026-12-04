#!/bin/bash
# snap7 P4 local driver: plus_socp.py sweeps (2 single-threaded jobs, memcap 290 MB). Output: Borsuk/agents/snap7/p4/*.jsonl
cd /Users/adriansager/playground/riemann/Borsuk/agents/snap7
mkdir -p p4
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MallocLargeCache=0
run() { bash ../../../.scratch/memcap.sh 290 3000 uv run --no-project --with numpy --with cvxpy --with clarabel python plus_socp.py "$@"; }
( for r in 0.29 0.30 0.31 0.32 0.33 0.34 0.35 0.36 0.365 0.37; do run 4 $r 400 0.15 11 > p4/L_4_${r}_n15.jsonl 2>&1; done ) &
( for r in 0.30 0.32 0.34 0.36; do run 4 $r 400 0.35 12 > p4/L_4_${r}_n35.jsonl 2>&1; done; for r in 0.32 0.36 0.38 0.40; do run 5 $r 200 0.15 13 > p4/L_5_${r}_n15.jsonl 2>&1; done ) &
wait
echo DONE > p4/ALLDONE
