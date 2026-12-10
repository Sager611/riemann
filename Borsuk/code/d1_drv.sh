#!/bin/bash
# run N workers of d1_local_sat2.py under one memcap (one polling loop instead of N): bash Borsuk/code/d1_drv.sh N TL
N=$1; TL=$2
for w in $(seq 0 $((N - 1))); do
  uv run --no-project --with numpy --with python-sat python Borsuk/code/d1_local_sat2.py $w $N $TL > ${RIEMANN_PATH_235E6B1DD4:-input-235e6b1dd4-$w} 2>&1 &
done
wait
