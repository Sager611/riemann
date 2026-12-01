#!/bin/bash
# D16 driver: for each window (R Rs): whole-pool colourings, then B4-reduced B&B lenses on the hard thresholds.
for w in "$@"; do
  set -- $w
  uv run --no-project --with numpy python Borsuk/code/oct_pool.py $1 $2 pool Borsuk/.scratch/oct.jsonl
  uv run --no-project python Borsuk/.scratch/oct_rest_mk.py
  while read a b p q; do
    uv run --no-project --with numpy python Borsuk/code/oct_pool.py $a $b lens Borsuk/.scratch/oct_bnb.jsonl $p $q 2>&1 | tail -1
  done < Borsuk/.scratch/oct_rest.txt
done
