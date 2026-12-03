#!/bin/bash
# aws_tilemip.sh (agent t4dep): convex-tiling barrier pilot (MILP feasibility) at the regular configuration r = 0.35, T = 1.0.
mkdir -p Borsuk/agents/t4dep/aws/tilemip $HOME/t4d
gcc -O2 -shared -fPIC -o $HOME/t4d/libt4d.so Borsuk/agents/t4dep/t4d_lib.c -lm
export T4D_LIB=$HOME/t4d/libt4d.so
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 POOL=10000
Q=0.933333,0.933333,0.933333,0.933333,0.933333,0.933333
for N in 100 200 300 400; do for S in 1 2; do
  $PY Borsuk/agents/t4dep/tilemip.py $Q 1.0 $N $S 3000 Borsuk/agents/t4dep/aws/tilemip/col_${N}_${S}.npy > Borsuk/agents/t4dep/aws/tilemip/r035_N${N}_s${S}.log 2>&1 &
done; done
wait
echo ALLDONE
