#!/bin/bash
# AWS portfolio (run from ~/riemann on the compute box): parallel Borsuk searches.  Logs in Borsuk/.scratch/aws_*.out.
export BORSUK_PY=$HOME/venv/bin/python OMP_NUM_THREADS=1 MallocLargeCache=0 PATH=$HOME/.local/bin:$PATH
PY=$BORSUK_PY
ico_window() {   # R Rs : pool colourings, then hard thresholds 6 at a time, 10 lens workers each
  $PY Borsuk/code/icosian_pool.py $1 $2 5 Borsuk/.scratch/ico.jsonl
  flock Borsuk/.scratch/ico.lock $PY Borsuk/.scratch/ico_rest_mk.py
  awk -v R=$1 -v S=$2 '$1==R && $2==S' Borsuk/.scratch/ico_rest.txt | xargs -P 6 -L 1 bash -c 'PAR=10 $BORSUK_PY Borsuk/code/ico_bnb.py $0 $1 $2 $3 Borsuk/.scratch/ico_bnb.jsonl 2>/dev/null | tail -1'
}
oct_window() {   # R Rs
  $PY Borsuk/code/oct_pool.py $1 $2 pool Borsuk/.scratch/oct.jsonl
  flock Borsuk/.scratch/oct.lock $PY Borsuk/.scratch/oct_rest_mk.py
  awk -v R=$1 -v S=$2 '$1==R && $2==S' Borsuk/.scratch/oct_rest.txt | xargs -P 4 -L 1 bash -c 'PAR=6 $BORSUK_PY Borsuk/code/oct_pool.py $0 $1 lens Borsuk/.scratch/oct_bnb.jsonl $2 $3 2>/dev/null | tail -1'
}
lat() {   # LAT SMIN SMAX PAR
  PAR=$4 $PY Borsuk/code/d2_bnb.py $1 $2 $3 Borsuk/.scratch/d2_bnb.jsonl 86400
}
( ico_window 2.3 1.5; ico_window 2.0 1.8 ) > Borsuk/.scratch/aws_ico.out 2>&1 &
( oct_window 3.0 2.5; oct_window 4.0 2.0; oct_window 3.5 2.5; oct_window 3.0 3.0 ) > Borsuk/.scratch/aws_oct.out 2>&1 &
( lat Z4 51 70 4; lat D4 52 70 4 ) > Borsuk/.scratch/aws_lat4a.out 2>&1 &
( lat A4 52 70 4 ) > Borsuk/.scratch/aws_lat4b.out 2>&1 &
( lat Z5 18 24 6; lat D5 18 24 6 ) > Borsuk/.scratch/aws_lat5.out 2>&1 &
( lat Z6 11 14 6; lat D6 12 14 6 ) > Borsuk/.scratch/aws_lat6.out 2>&1 &
( lat Z7 2 8 6; lat D7 2 8 6 ) > Borsuk/.scratch/aws_lat7.out 2>&1 &
( lat E8 16 24 8 ) > Borsuk/.scratch/aws_e8lat.out 2>&1 &
( for t in -8 -4 0; do BNB_TL=172800 PAR=12 $PY Borsuk/code/e8s2_lens_bnb.py $t 9 Borsuk/.scratch/e8s2lens.jsonl; done ) > Borsuk/.scratch/aws_e8s2.out 2>&1 &
wait
echo PORTFOLIO_DONE
