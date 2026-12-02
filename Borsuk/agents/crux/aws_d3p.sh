#!/bin/bash
# usage (on AWS): bash Borsuk/agents/crux/aws_d3p.sh -- Claim D3' on many adversarial sets
export OMP_NUM_THREADS=1; mkdir -p Borsuk/agents/crux/out
run() { SAVEALL=Borsuk/agents/crux/out/sets_$1.npy timeout 9000 $PY Borsuk/agents/crux/tri_rule_test.py $2 $3 $1 $4 $5 > Borsuk/agents/crux/aws/d3p_gen_$1.log 2>&1; timeout 3000 $PY Borsuk/agents/crux/d3prime_test.py Borsuk/agents/crux/out/sets_$1.npy > Borsuk/agents/crux/aws/d3p_$1.log 2>&1; }
run 201 120 150 2 Borsuk/agents/crux/out/d3b_seed.npy &
run 202 120 150 2 Borsuk/agents/crux/out/d3b_seed.npy &
run 203 120 150 3 Borsuk/agents/crux/out/d3b_seed.npy &
run 204 60 260 3 Borsuk/agents/crux/out/d3b_seed.npy &
run 205 150 150 3 &
run 206 150 150 1 &
wait; echo ALLDONE
