#!/bin/bash
# D15 driver: for each window (R Rs): whole-pool colourings, then H4-reduced B&B lenses on the hard thresholds.
for w in "$@"; do
  set -- $w
  uv run --no-project --with numpy --with python-sat python Borsuk/code/icosian_pool.py $1 $2 5 Borsuk/.scratch/ico.jsonl
  uv run --no-project python Borsuk/.scratch/ico_rest_mk.py
  while read a b p q; do
    uv run --no-project --with numpy --with python-sat python Borsuk/code/ico_bnb.py $a $b $p $q Borsuk/.scratch/ico_bnb.jsonl 2>&1 | tail -1
  done < Borsuk/.scratch/ico_rest.txt
done
