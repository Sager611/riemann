#!/bin/bash
# aws_cs2.sh (agent t4dep): CPD multistart with many sites (K = 8..12), numerical. Run on the AWS box from ~/riemann.
set -e
mkdir -p $HOME/t4d Borsuk/agents/t4dep/aws
gcc -O2 -shared -fPIC -o $HOME/t4d/libt4d.so Borsuk/agents/t4dep/t4d_lib.c -lm
export T4D_LIB=$HOME/t4d/libt4d.so OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 KLIST=8,9,10,11,12
run() { $PY Borsuk/agents/t4dep/cpdsearch.py $1 $2 $3 Borsuk/agents/t4dep/aws/cs2_$4.jsonl 200 > Borsuk/agents/t4dep/aws/cs2_$4.log 2>&1 & }
run 1,1,1,1,1,0.727273 40 31 s0360a
run 1,1,1,1,1,0.727273 40 32 s0360b
run 1,1,1,1,1,0.619048 40 33 s0355a
run 1,1,1,1,1,0.619048 40 34 s0355b
run 1,1,1,1,1,0.619048 40 35 s0355c
run 1,1,1,1,1,0.5 40 36 s0350a
run 0.933333,0.933333,0.933333,0.933333,0.933333,0.933333 40 37 r0350a
run 0.933333,0.933333,0.933333,0.933333,0.933333,0.933333 40 38 r0350b
run 0.946667,0.946667,0.946667,0.946667,0.946667,0.946667 40 39 r0355a
run 0.946667,0.946667,0.946667,0.946667,0.946667,0.946667 40 40 r0355b
run 0.888889,0.888889,0.888889,0.888889,0.888889,0.888889 40 41 r0333a
run 0.888889,0.888889,0.888889,0.888889,0.888889,0.888889 40 42 r0333b
wait
echo ALLDONE
