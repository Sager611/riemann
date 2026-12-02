#!/bin/bash
# (on AWS) canonical TRI2 test on the d3p sets
export OMP_NUM_THREADS=1
for s in 201 202 203 205 206; do ( $PY Borsuk/agents/crux/canon_test.py 1.41421356 Borsuk/agents/crux/out/sets_$s.npy > Borsuk/agents/crux/aws/canon_$s.log 2>&1 ) & done
( $PY Borsuk/agents/crux/canon_test.py 1.2 Borsuk/agents/crux/out/sets_201.npy > Borsuk/agents/crux/aws/canon_201_e12.log 2>&1 ) &
wait; echo ALLDONE
