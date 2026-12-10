#!/bin/bash
cd $(git rev-parse --show-toplevel)
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-1}" OPENBLAS_NUM_THREADS="${OPENBLAS_NUM_THREADS:-1}" VECLIB_MAXIMUM_THREADS="${VECLIB_MAXIMUM_THREADS:-1}" MallocLargeCache="${MallocLargeCache:-0}" UV_OFFLINE="${UV_OFFLINE:-1}"
R() { python-sat python Borsuk/agents/graph/code/crit_sub.py "$@" > /dev/null 2>&1; }
(R SG 8 2 8 30 11 Borsuk/agents/graph/out/critsub_SG82.jsonl; R SG 10 3 4 20 13 Borsuk/agents/graph/out/critsub_SG103.jsonl; R SG 11 3 3 15 15 Borsuk/agents/graph/out/critsub_SG113.jsonl) &
(R KG 8 2 6 30 12 Borsuk/agents/graph/out/critsub_KG82.jsonl; R SG 9 2 6 20 14 Borsuk/agents/graph/out/critsub_SG92.jsonl) &
wait
echo done > Borsuk/agents/graph/out/critsub_DONE
