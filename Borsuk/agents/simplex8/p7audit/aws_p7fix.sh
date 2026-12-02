#!/bin/bash
# simplex8 audit (AWS): replay p7cert's certified leaves with the FIXED p7cert (audit fixes 1-3), 12 processes.
set -e
cd ~/riemann
O=Borsuk/agents/simplex8/aws/p7fix
mkdir -p $O
sha256sum Borsuk/agents/simplex8/p7audit/p7cert_fixed.c > $O/p7cert_fixed_c.sha256
gcc -O2 -ffp-contract=off -o $O/p7cert_fixed_linux Borsuk/agents/simplex8/p7audit/p7cert_fixed.c -lm
for o in 0 1 2 3 4 5 6 7 8 9 10 11; do
  ( for R in 0.385 0.386 0.388; do
      OMP_NUM_THREADS=1 $PY Borsuk/agents/simplex8/p7audit_replay.py $R Borsuk/agents/simplex8/p7audit/leaves/drv_$R.jsonl $O/p7cert_fixed_linux $O/replay_${R}_$o.jsonl 12 $o > $O/replay_${R}_$o.out 2>&1
    done ) &
done
wait
echo ALLDONE
