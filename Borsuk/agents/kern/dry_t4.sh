#!/bin/bash
# agent kern: local dry run (chunk theorems by sorry) of the T4 + P10 assembly chain.
cd $(git rev-parse --show-toplevel)
K=Borsuk/agents/kern; D=${RIEMANN_PATH_6DDBF9339F:-input-6ddbf9339f}; S=$K/src; M=${RIEMANN_PATH_D2636B44A3:-input-d2636b44a3}; L7=Borsuk/agents/lean7
rm -rf $D; mkdir -p $D
export KERN_DRY=1
uv run --no-project python $K/gen_t4.py t4 T4 $L7/lk/mods/L7T4.lean certData $D 32 640 > $D/gen.txt
uv run --no-project python $K/gen_t4.py t4h P10 $L7/lk/mods/L7T4hC_P10.lean certData_P10 $D 32 640 >> $D/gen.txt
uv run --no-project python $K/mk_t4final.py $D $L7/lk/mods >> $D/gen.txt
uv run --no-project python $K/mk_t4split.py $D $L7/lk/mods/L7T4.lean >> $D/gen.txt
rm $D/L7T4a.lean
cp $L7/src/L7T4hRed.lean $L7/src/L7T4hChk.lean $S/KT4hBridge.lean $D/
export LEAN_PATH=$PWD/$D:$PWD/$S:$PWD/$M
mods="KP_T4 $(sed -n '2,100p' $D/KMODS_T4.txt | tr '\n' ' ') KT4Cert L7T4 L7T4hRed L7T4hChk KT4hBridge $(cat $D/KMODS_P10.txt | tr '\n' ' ') KT4hCert_P10 L7T4hC_P10"
for m in $mods; do
  s=$(date +%s)
  bash ${RIEMANN_PATH_E3929359E8:-input-e3929359e8.sh} -- lake env lean -j1 -o $D/$m.olean -i $D/$m.ilean $D/$m.lean > $D/$m.log 2>&1
  rc=$?
  echo "$m rc=$rc sec=$(( $(date +%s) - s ))" >> $D/BUILD.txt
  if [ $rc -ne 0 ]; then echo "STOP at $m" >> $D/BUILD.txt; break; fi
done
echo DRYDONE >> $D/BUILD.txt
