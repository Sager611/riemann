#!/bin/bash
# abstract HALF threshold scan; args: TS TCLIST NLIST SEEDS ITERS
TS=$1; TCS=$2; NS=$3; SEEDS=$4; IT=$5
for tc in $TCS; do for n in $NS; do for s in $(seq 1 $SEEDS); do
  $PY Borsuk/agents/ple3/abs_anneal.py $TS $tc $n $IT $((s * 1000 + n)) 2>&1 | head -3
done; done; done
