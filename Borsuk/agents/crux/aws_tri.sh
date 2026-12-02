#!/bin/bash
# usage (on AWS): bash Borsuk/agents/crux/aws_tri.sh -- numerical adversary for Tri120 / Tri120' with bulges
export OMP_NUM_THREADS=1; mkdir -p Borsuk/agents/crux/out
for s in 11 12 13 14; do ( timeout 7000 $PY Borsuk/agents/crux/tri_rule_test.py 150 100 $s > Borsuk/agents/crux/aws/tri_$s.log 2>&1 ) & done
for s in 21 22; do ( timeout 7000 $PY Borsuk/agents/crux/tri_rule_test.py 60 180 $s > Borsuk/agents/crux/aws/tri_$s.log 2>&1 ) & done
wait; echo ALLDONE
