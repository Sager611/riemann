#!/bin/bash
cd /Users/adriansager/playground/riemann
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MallocLargeCache=0 UV_OFFLINE=1
R() { bash .scratch/memcap.sh 290 2400 uv run --no-project --with numpy --with scipy --with python-sat python Borsuk/agents/graph/code/crit_sub.py "$@" > /dev/null 2>&1; }
(R SG 8 2 8 30 11 Borsuk/agents/graph/out/critsub_SG82.jsonl; R SG 10 3 4 20 13 Borsuk/agents/graph/out/critsub_SG103.jsonl; R SG 11 3 3 15 15 Borsuk/agents/graph/out/critsub_SG113.jsonl) &
(R KG 8 2 6 30 12 Borsuk/agents/graph/out/critsub_KG82.jsonl; R SG 9 2 6 20 14 Borsuk/agents/graph/out/critsub_SG92.jsonl) &
wait
echo done > Borsuk/agents/graph/out/critsub_DONE
