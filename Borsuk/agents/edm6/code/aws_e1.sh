#!/bin/bash
# edm6 E1/E1': RV_6 crossover (gk.py) and class-wide 5-diametral search (graph agent kdiam_search2.py), d = 6.
cd ~/riemann
O=Borsuk/agents/edm6/aws/e1
mkdir -p $O
export OMP_NUM_THREADS=1
for s in 1 2 3; do GK_OUT=$O/gk22_s$s.npy timeout 20000 $PY Borsuk/agents/edm6/code/gk.py 22 6 3 1500 $s > $O/gk22_s$s.json 2> $O/gk22_s$s.err & done
for s in 11 12 13 14; do GK_OUT=$O/gk29_s$s.npy timeout 20000 $PY Borsuk/agents/edm6/code/gk.py 29 6 4 120 $s > $O/gk29_s$s.json 2> $O/gk29_s$s.err & done
for s in 21 22 23; do KD_OUTDIR=$O timeout 11000 $PY Borsuk/agents/graph/code/kdiam_search2.py 6 5 29 10000000 $s mix 10800 > $O/kd29_s$s.json 2> $O/kd29_s$s.err & done
KD_SEP=0.1 KD_OUTDIR=$O timeout 11000 $PY Borsuk/agents/graph/code/kdiam_search2.py 6 5 29 10000000 24 rand 10800 > $O/kd29sep_s24.json 2> $O/kd29sep_s24.err &
wait
