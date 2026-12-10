#!/bin/bash
# clean rebuild of all modules in dependency order; summary to [local file]
cd $(git rev-parse --show-toplevel)
rm -rf ${RIEMANN_PATH_62F5B5517C:-input-62f5b5517c}; mkdir -p ${RIEMANN_PATH_A41B752550:-input-a41b752550}
L=${RIEMANN_PATH_CEF615D6DD:-input-cef615d6dd.log}; : > $L
MODS="Groups ListAux Conj310 A228728 FieldsBase Conj49 Conj49b Conj49c MO316143 WangSun Roots RealInst CircAux F8Defs F8Add F8Mul F8DistL F8DistR F8 F8Search F8Leaf0 F8Leaf1 F8Leaf2 F8Leaf3 F8Top F9Defs F9Add F9Mul F9DistL F9DistR F9 F9Search"
for i in $(seq 0 17); do MODS="$MODS F9Leaf$i"; done
MODS="$MODS F9Top A229827"
for m in $MODS; do
  out=$(bash ${RIEMANN_PATH_B2B07D92D9:-input-b2b07d92d9.sh} $m 900 2>&1)
  rc=$(echo "$out" | tail -1 | awk '{print $3}')
  fp=$(echo "$out" | rg '^footprint' | awk '{print $2}')
  err=$(rg -c 'error' ${RIEMANN_PATH_75DF4E5489:-input-75df4e5489-$m})
  warn=$(rg -c 'warning' ${RIEMANN_PATH_75DF4E5489:-input-75df4e5489-$m})
  ax=$(rg "depends on axioms" ${RIEMANN_PATH_75DF4E5489:-input-75df4e5489-$m} | tr '\n' ' ')
  echo "$m $rc footprint=${fp}MB errors=${err:-0} warnings=${warn:-0} $ax" >> $L
done
echo DONE >> $L
