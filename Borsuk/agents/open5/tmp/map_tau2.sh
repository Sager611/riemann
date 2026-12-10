#!/bin/bash
cd $(git rev-parse --show-toplevel)
O=Borsuk/agents/open5
for f in Borsuk/agents/low5/confs/drq_0.3705_0.json Borsuk/agents/low5/confs/drq_0.3705_1.json Borsuk/agents/low5/confs/drq_0.3705_2.json Borsuk/agents/low5/confs/drq_0.371_0.json Borsuk/agents/low5/confs/drq_0.371_2.json Borsuk/agents/low5/confs/drq_0.372_0.json Borsuk/agents/low5/confs/drq_0.372_1.json Borsuk/agents/low5/confs/conf_faD_drq_0.3705_0.json Borsuk/agents/low5/confs/conf_faD_drq_0.3705_2.json Borsuk/agents/low5/confs/conf_faD_drq_0.372_1.json; do
  for fr in al pow; do
    OMP_NUM_THREADS="${OMP_NUM_THREADS:-1}" MallocLargeCache="${MallocLargeCache:-0}" uv run --no-project --with numpy --with scipy python $O/kkm_block.py $f $fr 16 4 0.0 2>/dev/null | tail -1
  done
done
