#!/bin/bash
# long lens runs: NW workers under one memcap; usage: d1_lens_long_drv.sh OUT TL NW FILES...
OUT=$1; TL=$2; NW=$3; shift 3
for w in $(seq 0 $((NW-1))); do
  uv run --no-project --with numpy --with python-sat python Borsuk/code/d1_lens_long.py $OUT $TL $w $NW "$@" > ${RIEMANN_PATH_5836E83EB4:-input-5836e83eb4-$w} 2>&1 &
done
wait
