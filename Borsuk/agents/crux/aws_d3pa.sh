#!/bin/bash
# usage (on AWS): bash Borsuk/agents/crux/aws_d3pa.sh -- CEGAR adversary against D3'
export OMP_NUM_THREADS=1; mkdir -p Borsuk/agents/crux/out
for s in 1 2 3 4 5 6 7 8; do ( timeout 10000 $PY Borsuk/agents/crux/d3p_adversary.py 400 $s > Borsuk/agents/crux/aws/d3pa_$s.log 2>&1 ) & done
wait; echo ALLDONE
