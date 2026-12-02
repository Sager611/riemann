#!/bin/bash
# usage (on AWS): bash Borsuk/agents/crux/aws_x3.sh -- CEGAR adversary against TRI3/TRI2
export OMP_NUM_THREADS=1; mkdir -p Borsuk/agents/crux/out
for s in 1 2 3 4 5; do ( timeout 10000 $PY Borsuk/agents/crux/x3_adversary.py 400 $s > Borsuk/agents/crux/aws/x3_$s.log 2>&1 ) & done
wait; echo ALLDONE
