#!/bin/bash
# (on AWS) canonical-TRI2 adversary
export OMP_NUM_THREADS=1; mkdir -p Borsuk/agents/crux/out
i=0; for s in 1 2 3 4 5 6 7 8; do ns=$(( (s % 3) * 30 )); ( timeout 10000 $PY Borsuk/agents/crux/canon_adv.py 400 $s $ns > Borsuk/agents/crux/aws/canonadv_$s.log 2>&1 ) & done
wait; echo ALLDONE
