#!/bin/bash
# one process per instance; worker W of N handles indices W, W+N, ...
cd $(git rev-parse --show-toplevel)
export MallocLargeCache="${MallocLargeCache:-0}" OMP_NUM_THREADS="${OMP_NUM_THREADS:-1}" VECLIB_MAXIMUM_THREADS="${VECLIB_MAXIMUM_THREADS:-1}"
W=$1; N=$2; TL=$3; TOT=$4
for ((i=W; i<TOT; i+=N)); do
  bash ${RIEMANN_PATH_800FC4CD4A:-input-800fc4cd4a.sh} 300 $((TL+600)) uv run --no-project --with numpy --with python-sat python Borsuk/code/d1_lean.py ${RIEMANN_PATH_B73F000358:-input-b73f000358.jsonl} $W $N $TL $i >> ${RIEMANN_PATH_E7F1836B82:-input-e7f1836b82-$W} 2>&1
done
echo worker $W done >> ${RIEMANN_PATH_E7F1836B82:-input-e7f1836b82-$W}
