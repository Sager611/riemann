#!/bin/bash
# geometric TC/TS scan over row configurations (cross4: conflicted cross pairs with rigid partners RIGID; row_geom: same-cell)
RIG=$1
for r in 0.305 0.31 0.315 0.32 0.325 0.33 0.333333333333; do
  th=$($PY -c "import math;print(2*math.degrees(math.asin(1/(2*math.sqrt($r))))-0.01)")
  for cfg in "120 120" "$th $($PY -c "print(360-2*$th)")" "$($PY -c "print((360-$th)/2)") $($PY -c "print((360-$th)/2)")"; do
    echo "== r $r cfg $cfg"
    RIGID=$RIG $PY Borsuk/agents/ple3/cross4.py $r $cfg 40 1 2>&1 | awk '/min cross/'
    $PY Borsuk/agents/ple3/row_geom.py $r $cfg 0.25 0.998001 0.015 2>&1 | awk '/^same/'
  done
done
