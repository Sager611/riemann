#!/bin/bash
# D15 driver: for each window (R Rs): whole-pool colourings, then H4-reduced B&B lenses on the hard thresholds.
for w in "$@"; do
  set -- $w
  uv run --no-project --with numpy --with python-sat python Borsuk/code/icosian_pool.py $1 $2 5 ${RIEMANN_PATH_6917F86D57:-input-6917f86d57.jsonl}
  uv run --no-project python ${RIEMANN_PATH_4D0D77BCE1:-input-4d0d77bce1.py}
  while read a b p q; do
    uv run --no-project --with numpy --with python-sat python Borsuk/code/ico_bnb.py $a $b $p $q ${RIEMANN_PATH_2556AAA11C:-input-2556aaa11c.jsonl} 2>&1 | tail -1
  done < ${RIEMANN_PATH_B0011A005F:-input-b0011a005f.txt}
done
