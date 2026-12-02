#!/bin/bash
# kill_f.sh: stop the old slice [0, 0.26] cell 0 facet runs (agent dr5)
for i in 1 2; do pkill -f 'slice_run.py 0 0.26 Borsuk/agents/dr5/out/agg_0_0.26.npz'; sleep 2; done
