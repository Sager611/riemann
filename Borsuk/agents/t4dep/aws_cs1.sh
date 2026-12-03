#!/bin/bash
# aws_cs1.sh (agent t4dep): CPD multistart search on 12 configurations (numerical). Run on the AWS box from ~/riemann.
set -e
mkdir -p $HOME/t4d Borsuk/agents/t4dep/aws
gcc -O2 -shared -fPIC -o $HOME/t4d/libt4d.so Borsuk/agents/t4dep/t4d_lib.c -lm
export T4D_LIB=$HOME/t4d/libt4d.so OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
run() { $PY Borsuk/agents/t4dep/cpdsearch.py $1 $2 $3 Borsuk/agents/t4dep/aws/cs1_$4.jsonl 120 > Borsuk/agents/t4dep/aws/cs1_$4.log 2>&1 & }
run 1,1,1,1,1,0.727273 60 11 s0360a
run 1,1,1,1,1,0.727273 60 12 s0360b
run 1,1,1,1,1,0.777778 60 13 s03625a
run 1,1,1,1,1,0.777778 60 14 s03625b
run 1,1,1,1,1,0.826087 60 15 s0365a
run 1,1,1,1,1,0.826087 60 16 s0365b
run 1,1,1,1,1,0.619048 60 17 s0355
run 1,1,1,1,1,0.5 60 18 s0350
run 0.933333,0.933333,0.933333,0.933333,0.933333,0.933333 60 19 r0350
run 0.92,0.92,0.92,0.92,0.92,0.92 60 20 r0345
run 0.906667,0.906667,0.906667,0.906667,0.906667,0.906667 60 21 r0340
run 0.888889,0.888889,0.888889,0.888889,0.888889,0.888889 60 22 r0333
wait
echo ALLDONE
