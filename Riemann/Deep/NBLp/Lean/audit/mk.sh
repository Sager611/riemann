#!/bin/bash
# usage: mk.sh <Module>  (compiles Riemann/Deep/NBLp/Lean/<Module>.lean; oleans to [local file])
cd $(git rev-parse --show-toplevel)
O=$${RIEMANN_PATH_49BCF41E29:-input-49bcf41e29}
mkdir -p $O/Riemann/Deep/NBLp/Lean
n=$1
L=${RIEMANN_PATH_E85B78ED62:-input-e85b78ed62-$n}
M=${RIEMANN_PATH_CB49CBED4D:-input-cb49cbed4d-$n}
: > $M
perl -e 'alarm 1500; exec @ARGV' lake env sh -c "LEAN_PATH=\"$O:\$LEAN_PATH\" exec lean -o $O/Riemann/Deep/NBLp/Lean/$n.olean Riemann/Deep/NBLp/Lean/$n.lean" > $L 2>&1 &
P=$!
while kill -0 $P 2>/dev/null; do
  for q in $(pgrep -f "lean -o $O/Riemann/Deep/NBLp/Lean/$n.olean"); do
    echo "$(date +%T) $q $(top -l 1 -pid $q -stats mem | tail -1)" >> $M
  done
  sleep 8
done
wait $P
echo "EXIT $?" >> $L
echo "peak: $(awk '{print $3}' $M | sort -h | tail -1)" >> $L

