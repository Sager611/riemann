#!/bin/bash
# D16 driver: for each window (R Rs): whole-pool colourings, then B4-reduced B&B lenses on the hard thresholds.
for w in "$@"; do
  set -- $w
  uv run --no-project --with numpy python Borsuk/code/oct_pool.py $1 $2 pool ${RIEMANN_PATH_D12AADE7EB:-input-d12aade7eb.jsonl}
  uv run --no-project python ${RIEMANN_PATH_CEB6D096AD:-input-ceb6d096ad.py}
  while read a b p q; do
    uv run --no-project --with numpy python Borsuk/code/oct_pool.py $a $b lens ${RIEMANN_PATH_B75C6118AD:-input-b75c6118ad.jsonl} $p $q 2>&1 | tail -1
  done < ${RIEMANN_PATH_89612ED2DB:-input-89612ed2db.txt}
done
