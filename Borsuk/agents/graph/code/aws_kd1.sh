#!/bin/bash
# AWS driver: k-diametral configuration searches (counting route). 12 processes, each 3 h.
cd ~/riemann
OUT=Borsuk/agents/graph/aws/kd1
mkdir -p $OUT
export OMP_NUM_THREADS=1 KD_OUTDIR=$OUT
run() { # tag sep d k N mode seed
  KD_SEP=$2 timeout 11000 $PY Borsuk/agents/graph/code/kdiam_search2.py $3 $4 $5 10000000 $7 $6 10800 > $OUT/$1.json 2> $OUT/$1.err &
}
run d4k4s0 0 4 4 16 mix 101
run d4k4s1 0.1 4 4 16 rand 102
run d5k4s0 0 5 4 19 mix 103
run d5k4s1 0.1 5 4 19 rand 104
run d6k4s0 0 6 4 22 mix 105
run d6k4s1 0.1 6 4 22 rand 106
run d7k4s0 0 7 4 25 mix 107
run d7k4s1 0.1 7 4 25 rand 108
run d4k5s0 0 4 5 21 mix 109
run d4k5s1 0.1 4 5 21 rand 110
run d5k5s0 0 5 5 25 mix 111
run d5k5s1 0.1 5 5 25 rand 112
wait
echo ALLDONE > $OUT/ALLDONE
