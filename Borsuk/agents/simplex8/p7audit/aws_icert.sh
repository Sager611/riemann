#!/bin/bash
# simplex8 audit (AWS): independent re-certification of p7cert's certified leaves with icert (own code), 12 processes.
# v2 (02:05 UTC): exact K columns enclosed in intervals, NaN fail-closed, minsig guard (reviewer findings).
set -e
cd ~/riemann
O=Borsuk/agents/simplex8/aws/icert2
mkdir -p $O
sha256sum Borsuk/agents/simplex8/p7audit/icert.c > $O/icert_c.sha256
gcc --version | head -1 > $O/gcc.txt
gcc -O2 -ffp-contract=off -o $O/icert_linux Borsuk/agents/simplex8/p7audit/icert.c -lm
export ICERT_BIN=$O/icert_linux
$ICERT_BIN < Borsuk/agents/simplex8/p7audit/smoke_icert.in > $O/smoke.out 2>&1 || true
for o in 0 1 2 3 4 5 6 7 8 9 10 11; do
  ( for R in 0.388 0.386 0.385; do
      OMP_NUM_THREADS=1 $PY Borsuk/agents/simplex8/p7audit_icert.py $R Borsuk/agents/simplex8/p7audit/leaves/drv_$R.jsonl $O/icert_${R}_$o.jsonl 12 $o 3000000 3 > $O/icert_${R}_$o.out 2>&1
    done ) &
done
wait
echo ALLDONE
