#!/bin/bash
# aws_band.sh (agent t4dep): band certification at r1 = $1 for the 30 canonical cones (12 workers). Run on the AWS box from ~/riemann.
set -e
R1=$1; TAG=$2
mkdir -p $HOME/t4d Borsuk/agents/t4dep/aws/$TAG
gcc -O2 -shared -fPIC -o $HOME/t4d/libt4d.so Borsuk/agents/t4dep/t4d_lib.c -lm
gcc -O2 -o $HOME/t4d/t4pd Borsuk/agents/t4dep/t4pd.c -lm
export T4D_LIB=$HOME/t4d/libt4d.so OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
worker() { for c in "$@"; do $PY Borsuk/agents/t4dep/band.py $R1 $c Borsuk/agents/t4dep/aws/$TAG 3 $HOME/t4d/t4pd >> Borsuk/agents/t4dep/aws/$TAG/w$1.log 2>&1; done; }
for w in 0 1 2 3 4 5 6 7 8 9 10 11; do
  cs=""; for c in $(seq $w 12 29); do cs="$cs $c"; done
  worker $cs &
done
wait
echo ALLDONE
