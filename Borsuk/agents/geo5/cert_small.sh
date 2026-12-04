#!/bin/bash
# cert_small.sh (agent geo5): exact dimension-free certificates (sdpcert.py) for every SEP-1c minimal obstruction with <= 4 points
# (five clusters), T = 99/100, r in [0.3042, 0.3745]; each certificate is then checked by the independent verifier.
cd "$(dirname "$0")"
for i in $(seq 0 10); do
  out=certs/sdpcert_s$i.json
  [ -f $out ] && continue
  python sdpcert.py enum/obs2_m5_k5.jsonl $i 99 100 $out 3042/10000 3745/10000 40000 2>&1 | grep -v Warn | tail -1
  python3 sdpcert_verify.py $out | tail -1
done

