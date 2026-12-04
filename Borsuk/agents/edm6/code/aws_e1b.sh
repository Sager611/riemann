#!/bin/bash
# edm6 E1b: RV_6, alpha <= 3, n = 22 with strict margin (gk.py args: n d k STARTS SEED t margin); kdiam (5-diametral, 29 pts) relaunch with local copy.
cd ~/riemann
O=Borsuk/agents/edm6/aws/e1
mkdir -p $O
export OMP_NUM_THREADS=1
for m in 0.002 0.005 0.01; do GK_OUT=$O/gk22_m$m.npy timeout 20000 $PY Borsuk/agents/edm6/code/gk.py 22 6 3 3000 7 0.16666666666666666 $m > $O/gk22_m$m.json 2> $O/gk22_m$m.err & done
for s in 21 22; do KD_OUTDIR=$O timeout 11000 $PY Borsuk/agents/edm6/code/kdiam_search2.py 6 5 29 10000000 $s mix 10800 > $O/kd29_s$s.json 2> $O/kd29_s$s.err & done
wait
