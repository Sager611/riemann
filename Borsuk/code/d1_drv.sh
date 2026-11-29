#!/bin/bash
# run N workers of d1_local_sat2.py under one memcap (one polling loop instead of N): bash Borsuk/code/d1_drv.sh N TL
N=$1; TL=$2
for w in $(seq 0 $((N - 1))); do
  uv run --no-project --with numpy --with python-sat python Borsuk/code/d1_local_sat2.py $w $N $TL > Borsuk/.scratch/d1ls_$w.out 2>&1 &
done
wait
