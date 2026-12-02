#!/bin/bash
# usage (on AWS): bash Borsuk/agents/crux/aws_x3b.sh -- CEGAR adversary targeting TRI2
export OMP_NUM_THREADS=1; mkdir -p Borsuk/agents/crux/out
for s in 11 12 13 14 15 16; do ( TARGET=tri2 timeout 12000 $PY Borsuk/agents/crux/x3_adversary.py 600 $s > Borsuk/agents/crux/aws/x3b_$s.log 2>&1 ) & done
wait; echo ALLDONE
