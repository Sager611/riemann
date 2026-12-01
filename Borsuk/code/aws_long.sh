#!/bin/bash
# AWS long jobs (on-demand box): K = 9 lenses (E8 lattice s = 16-24; E8 second shell 120, 104.48, 90 deg), orbital branching on
export BORSUK_PY=$HOME/venv/bin/python OMP_NUM_THREADS=1 MallocLargeCache=0 PATH=$HOME/.local/bin:$PATH BNB_CAP=3000
PY=$BORSUK_PY
( PAR=14 $PY Borsuk/code/d2_bnb.py E8 16 24 Borsuk/.scratch/d2_bnb.jsonl 172800 ) > Borsuk/.scratch/aws_e8lat.out 2>&1 &
for t in -8 -4 0; do ( BNB_TL=172800 PAR=6 $PY Borsuk/code/e8s2_lens_bnb.py $t 9 Borsuk/.scratch/e8s2lens.jsonl ) > Borsuk/.scratch/aws_e8s2_$t.out 2>&1 & done
wait
echo LONG_DONE > Borsuk/.scratch/aws_long_done.out
