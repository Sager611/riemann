#!/bin/bash
# AWS portfolio, second wave: c(5) on {-2..2}^5 (lens-parallel), icosian window (2.0, 2.0)
export BORSUK_PY=$HOME/venv/bin/python OMP_NUM_THREADS=1 MallocLargeCache=0 PATH=$HOME/.local/bin:$PATH
PY=$BORSUK_PY
( PAR=40 $PY Borsuk/code/c5_bnb.py 5 2 5 Borsuk/.scratch/c5_z52.jsonl ) > Borsuk/.scratch/aws_c5.out 2>&1 &
( $PY Borsuk/code/icosian_pool.py 2.0 2.0 5 Borsuk/.scratch/ico.jsonl; flock Borsuk/.scratch/ico.lock $PY Borsuk/.scratch/ico_rest_mk.py; awk '$1==2.0 && $2==2.0' Borsuk/.scratch/ico_rest.txt | xargs -P 8 -L 1 bash -c 'PAR=8 $BORSUK_PY Borsuk/code/ico_bnb.py $0 $1 $2 $3 Borsuk/.scratch/ico_bnb.jsonl 2>/dev/null | tail -1' ) > Borsuk/.scratch/aws_ico2.out 2>&1 &
wait
echo WAVE2_DONE
