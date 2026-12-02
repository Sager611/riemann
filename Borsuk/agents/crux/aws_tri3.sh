#!/bin/bash
# usage (on AWS): bash Borsuk/agents/crux/aws_tri3.sh -- generalised TRI2 (all j') against near-end clusters + dense seeds
export OMP_NUM_THREADS=1; mkdir -p Borsuk/agents/crux/out
for s in 81 82 83; do ( timeout 10000 $PY Borsuk/agents/crux/tri_rule_test.py 150 150 $s 3 Borsuk/agents/crux/out/d3b_seed.npy > Borsuk/agents/crux/aws/tri3_$s.log 2>&1 ) & done
for s in 84 85; do ( timeout 10000 $PY Borsuk/agents/crux/tri_rule_test.py 60 260 $s 3 Borsuk/agents/crux/out/d3b_seed.npy > Borsuk/agents/crux/aws/tri3_$s.log 2>&1 ) & done
for s in 86; do ( timeout 10000 $PY Borsuk/agents/crux/tri_rule_test.py 150 200 $s 3 > Borsuk/agents/crux/aws/tri3_$s.log 2>&1 ) & done
wait; echo ALLDONE
