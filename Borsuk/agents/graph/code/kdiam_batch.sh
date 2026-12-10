#!/bin/bash
# Runs a list of kdiam_search2.py jobs, 2 at a time, each under memcap (, LIMIT s). Results appended to OUT.
# Usage: bash kdiam_batch.sh OUT LIMIT "d k N STARTS SEED MODE" ...
OUT=$1; LIM=$2; shift 2
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-1}" OPENBLAS_NUM_THREADS="${OPENBLAS_NUM_THREADS:-1}" VECLIB_MAXIMUM_THREADS="${VECLIB_MAXIMUM_THREADS:-1}" MallocLargeCache="${MallocLargeCache:-0}" UV_OFFLINE="${UV_OFFLINE:-1}"
run() { python Borsuk/agents/graph/code/kdiam_search2.py $1 $((LIM-30)) 2>&1 | rg '^\{' >> $OUT; }
while [ $# -gt 0 ]; do
  run "$1" & p1=$!; shift
  if [ $# -gt 0 ]; then run "$1" & p2=$!; shift; wait $p2; fi
  wait $p1
done
echo DONE >> $OUT
