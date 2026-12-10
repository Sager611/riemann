#!/bin/bash
# agent kern: local dry run (chunk theorems by sorry) of the P7 assembly chain.
cd $(git rev-parse --show-toplevel)
K=Borsuk/agents/kern; D=${RIEMANN_PATH_209BAE10EB:-input-209bae10eb}; S=$K/src; M=${RIEMANN_PATH_D2636B44A3:-input-d2636b44a3}
rm -rf $D; mkdir -p $D
export KERN_DRY=1
uv run --no-project python $K/gen_p7.py Borsuk/agents/lean4/p7lean/P7Pow_3795.lean $D 16 2000 > $D/gen.txt
uv run --no-project python $K/mk_p7final.py $D >> $D/gen.txt
uv run --no-project python $K/mk_p7split.py $D >> $D/gen.txt
rm $D/L7Powa.lean
export LEAN_PATH=$PWD/$D:$PWD/$S:$PWD/$M
mods="$(cat $D/KMODS_P7.txt | tr '\n' ' ') KP7Cert L7Pow"
for m in $mods; do
  s=$(date +%s)
  bash ${RIEMANN_PATH_E3929359E8:-input-e3929359e8.sh} -- lake env lean -j1 -o $D/$m.olean -i $D/$m.ilean $D/$m.lean > $D/$m.log 2>&1
  rc=$?
  echo "$m rc=$rc sec=$(( $(date +%s) - s ))" >> $D/BUILD.txt
  if [ $rc -ne 0 ]; then echo "STOP at $m" >> $D/BUILD.txt; break; fi
done
echo DRYDONE >> $D/BUILD.txt
