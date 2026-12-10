#!/bin/bash
# continue the dry run from KT4hBridge
cd $(git rev-parse --show-toplevel)
K=Borsuk/agents/kern; D=${RIEMANN_PATH_6DDBF9339F:-input-6ddbf9339f}; S=$K/src; M=${RIEMANN_PATH_D2636B44A3:-input-d2636b44a3}
cp $S/KT4hBridge.lean $D/
export LEAN_PATH=$PWD/$D:$PWD/$S:$PWD/$M
mods="KT4hBridge $(cat $D/KMODS_P10.txt | tr '\n' ' ') KT4hCert_P10 L7T4hC_P10"
for m in $mods; do
  s=$(date +%s)
  bash ${RIEMANN_PATH_E3929359E8:-input-e3929359e8.sh} -- lake env lean -j1 -o $D/$m.olean -i $D/$m.ilean $D/$m.lean > $D/$m.log 2>&1
  rc=$?
  echo "$m rc=$rc sec=$(( $(date +%s) - s ))" >> $D/BUILD.txt
  if [ $rc -ne 0 ]; then echo "STOP at $m" >> $D/BUILD.txt; break; fi
done
echo DRYDONE2 >> $D/BUILD.txt
