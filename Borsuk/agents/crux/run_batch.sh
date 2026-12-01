#!/bin/bash
# usage: run_batch.sh OUTFILE TYPE NS SEED "rule r part" ...   (sequential; each job under memcap)
out=$1; typ=$2; ns=$3; seed=$4; shift 4
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MallocLargeCache=0 UV_OFFLINE=1
for job in "$@"; do
  set -- $job
  RULE=$1 bash .scratch/memcap.sh 290 900 uv run --no-project --with numpy --with scipy python Borsuk/agents/crux/crux_adv.py $typ $2 $ns $seed $3 >> $out 2>/dev/null
done
