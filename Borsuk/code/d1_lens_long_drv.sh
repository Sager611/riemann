#!/bin/bash
# long lens runs: NW workers under one memcap; usage: d1_lens_long_drv.sh OUT TL NW FILES...
OUT=$1; TL=$2; NW=$3; shift 3
for w in $(seq 0 $((NW-1))); do
  uv run --no-project --with numpy --with python-sat python Borsuk/code/d1_lens_long.py $OUT $TL $w $NW "$@" > Borsuk/.scratch/d1lens_long_$w.out 2>&1 &
done
wait
