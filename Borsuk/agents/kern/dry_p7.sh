#!/bin/bash
# agent kern: local dry run (chunk theorems by sorry) of the P7 assembly chain.
cd /Users/adriansager/playground/riemann
K=Borsuk/agents/kern; D=Borsuk/.scratch/kern/dryp7; S=$K/src; M=Borsuk/.scratch/kern/mods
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
  bash .scratch/lean4/leanrun.sh -- lake env lean -j1 -o $D/$m.olean -i $D/$m.ilean $D/$m.lean > $D/$m.log 2>&1
  rc=$?
  echo "$m rc=$rc sec=$(( $(date +%s) - s ))" >> $D/BUILD.txt
  if [ $rc -ne 0 ]; then echo "STOP at $m" >> $D/BUILD.txt; break; fi
done
echo DRYDONE >> $D/BUILD.txt
