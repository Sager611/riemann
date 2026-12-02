#!/bin/bash
# usage (on AWS): bash Borsuk/agents/crux/aws_tri2.sh -- adversarial tests of Tri120' (dense seeds + many cross edges)
export OMP_NUM_THREADS=1; mkdir -p Borsuk/agents/crux/out
for s in 31 32 33; do ( timeout 9000 $PY Borsuk/agents/crux/tri_rule_test.py 200 120 $s 2 Borsuk/agents/crux/out/d3b_seed.npy > Borsuk/agents/crux/aws/tri2_$s.log 2>&1 ) & done
for s in 41 42; do ( timeout 9000 $PY Borsuk/agents/crux/tri_rule_test.py 80 250 $s 2 Borsuk/agents/crux/out/d3b_seed.npy > Borsuk/agents/crux/aws/tri2_$s.log 2>&1 ) & done
for s in 51; do ( timeout 9000 $PY Borsuk/agents/crux/tri_rule_test.py 200 150 $s 2 > Borsuk/agents/crux/aws/tri2_$s.log 2>&1 ) & done
wait; echo ALLDONE
