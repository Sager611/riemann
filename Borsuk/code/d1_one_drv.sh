#!/bin/bash
# one process per open D1 threshold (original eager CEGAR); worker W of N handles indices W, W+N, ...
cd /Users/adriansager/playground/riemann
export MallocLargeCache=0 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
W=$1; N=$2; TL=$3; TOT=$4
for ((i=W; i<TOT; i+=N)); do
  echo "index $i" >> Borsuk/.scratch/d1_one_$W.out
  bash .scratch/memcap.sh 300 $((TL+900)) uv run --no-project --with numpy --with python-sat python Borsuk/code/d1_one.py $i $TL >> Borsuk/.scratch/d1_one_$W.out 2>&1
done
echo worker $W done >> Borsuk/.scratch/d1_one_$W.out
