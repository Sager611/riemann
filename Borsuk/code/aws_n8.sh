#!/bin/bash
# AWS lane n = 6-8 (on-demand box): non-obtuse subsets of {0,+-1}^n with orthogonality chi >= n + 2 (exact counterexamples in R^n),
# lattices Z8, D8 with 9 colours.  Orbital branching on (B symmetry).
export BORSUK_PY=$HOME/venv/bin/python OMP_NUM_THREADS=1 MallocLargeCache=0 PATH=$HOME/.local/bin:$PATH BNB_CAP=3000
PY=$BORSUK_PY
( PAR=8 $PY Borsuk/code/c5_bnb.py 6 1 7 Borsuk/.scratch/c6_z61.jsonl; PAR=8 $PY Borsuk/code/c5_bnb.py 7 1 8 Borsuk/.scratch/c7_z71.jsonl ) > Borsuk/.scratch/aws_c67.out 2>&1 &
( PAR=24 $PY Borsuk/code/c5_bnb.py 8 1 9 Borsuk/.scratch/c8_z81.jsonl ) > Borsuk/.scratch/aws_c8.out 2>&1 &
( PAR=12 $PY Borsuk/code/d2_bnb.py Z8 2 8 Borsuk/.scratch/d2_bnb.jsonl 172800 ) > Borsuk/.scratch/aws_z8.out 2>&1 &
( PAR=12 $PY Borsuk/code/d2_bnb.py D8 2 12 Borsuk/.scratch/d2_bnb.jsonl 172800 ) > Borsuk/.scratch/aws_d8.out 2>&1 &
wait
echo N8_DONE > Borsuk/.scratch/aws_n8_done.out
