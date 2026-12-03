#!/bin/bash
# continue the dry run from KT4hBridge
cd /Users/adriansager/playground/riemann
K=Borsuk/agents/kern; D=Borsuk/.scratch/kern/dry; S=$K/src; M=Borsuk/.scratch/kern/mods
cp $S/KT4hBridge.lean $D/
export LEAN_PATH=$PWD/$D:$PWD/$S:$PWD/$M
mods="KT4hBridge $(cat $D/KMODS_P10.txt | tr '\n' ' ') KT4hCert_P10 L7T4hC_P10"
for m in $mods; do
  s=$(date +%s)
  bash .scratch/lean4/leanrun.sh -- lake env lean -j1 -o $D/$m.olean -i $D/$m.ilean $D/$m.lean > $D/$m.log 2>&1
  rc=$?
  echo "$m rc=$rc sec=$(( $(date +%s) - s ))" >> $D/BUILD.txt
  if [ $rc -ne 0 ]; then echo "STOP at $m" >> $D/BUILD.txt; break; fi
done
echo DRYDONE2 >> $D/BUILD.txt
