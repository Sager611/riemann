#!/bin/bash
# usage: mk.sh Name [Name...]  -> builds [local file] sequentially, logs to [local file]
cd $(git rev-parse --show-toplevel)
O=${RIEMANN_PATH_16EFB13814:-input-16efb13814}
for n in "$@"; do
  lake env sh -c "LEAN_PATH=\"$O:\$LEAN_PATH\" perl -e 'alarm 900; exec @ARGV' lean -o $O/Riemann/Deep/LiRate/Lean/$n.olean Riemann/Deep/LiRate/Lean/$n.lean" > ${RIEMANN_PATH_E9B67EBE59:-input-e9b67ebe59-$n} 2>&1
  echo "EXIT $?" >> ${RIEMANN_PATH_E9B67EBE59:-input-e9b67ebe59-$n}
done
