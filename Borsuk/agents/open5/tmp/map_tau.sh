#!/bin/bash
# map_tau.sh — KKM thresholds (frames al, pow) at regular configurations and low5's fan-adversarial configurations (agent open5)
cd $(git rev-parse --show-toplevel)
O=Borsuk/agents/open5; mkdir -p $O/kkm/map
for r in 0.302 0.305 0.31 0.32 0.3333333 0.345 0.355 0.36 0.365 0.37 0.3745; do
  python3 -c "import json,sys; sys.path.insert(0,'$O'); from geom5 import regular_config; print(json.dumps({'P': regular_config($r).tolist(), 'r': $r}))" > $O/kkm/map/reg_$r.json
done
for f in $O/kkm/map/reg_*.json Borsuk/agents/low5/confs/conf_fa*.json; do
  for fr in al pow; do
    OMP_NUM_THREADS="${OMP_NUM_THREADS:-1}" MallocLargeCache="${MallocLargeCache:-0}" uv run --no-project --with numpy --with scipy python $O/kkm_block.py $f $fr 16 4 0.0 2>/dev/null | tail -1
  done
done
