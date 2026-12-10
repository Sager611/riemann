#!/bin/bash
# one process per open D1 threshold (original eager CEGAR); worker W of N handles indices W, W+N, ...
cd $(git rev-parse --show-toplevel)
export MallocLargeCache="${MallocLargeCache:-0}" OMP_NUM_THREADS="${OMP_NUM_THREADS:-1}" VECLIB_MAXIMUM_THREADS="${VECLIB_MAXIMUM_THREADS:-1}"
W=$1; N=$2; TL=$3; TOT=$4
for ((i=W; i<TOT; i+=N)); do
  echo "index $i" >> ${RIEMANN_PATH_4EFC4407DA:-input-4efc4407da-$W}
  bash ${RIEMANN_PATH_800FC4CD4A:-input-800fc4cd4a.sh} 300 $((TL+900)) uv run --no-project --with numpy --with python-sat python Borsuk/code/d1_one.py $i $TL >> ${RIEMANN_PATH_4EFC4407DA:-input-4efc4407da-$W} 2>&1
done
echo worker $W done >> ${RIEMANN_PATH_4EFC4407DA:-input-4efc4407da-$W}
