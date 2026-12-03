#!/bin/bash
# agent kern: kernel-checked T4 / T4h' certificate modules on the AWS box (make -j12: 12 lean processes, 1 thread each).
# Run: bash Borsuk/.scratch/aws_run.sh kern t4build 'bash Borsuk/agents/kern/aws_t4.sh'
K=$HOME/riemann/Borsuk/agents/kern
L7=$HOME/riemann/Borsuk/agents/lean7
B=$HOME/l7lean/kern
OUT=$K/aws/t4
export PATH=$HOME/.elan/bin:$PATH
PYB=python3
[ -n "$PY" ] && PYB=$PY
mkdir -p $B/mods $B/logs $OUT
ls -la $L7/lk/mods/L7T4.lean $L7/lk/mods/L7T4hC_P01.lean $L7/src/L7T4hRed.lean || exit 3
cp $K/src/KQCore.lean $K/src/KQBridge.lean $K/src/KT4Core.lean $K/src/KT4Bridge.lean $K/src/KT4hBridge.lean $B/mods/
cp $L7/src/L7T4hRed.lean $L7/src/L7T4hChk.lean $B/mods/
$PYB $K/mk_t4split.py $B/mods $L7/lk/mods/L7T4.lean
$PYB $K/gen_t4.py t4 T4 $L7/lk/mods/L7T4.lean certData $B/mods 32 640
for i in 01 02 03 04 05 06 07 08 09 10; do
  $PYB $K/gen_t4.py t4h P$i $L7/lk/mods/L7T4hC_P$i.lean certData_P$i $B/mods 32 640
done
$PYB $K/mk_t4final.py $B/mods $L7/lk/mods
$PYB $K/mk_makefile.py $B/mods $B/logs $HOME/l7lean KQCore KT4Core 'KP_*' 'KC_T4_*' L7T4a KQBridge KT4Bridge KA_T4 KT4Cert L7T4 L7T4hRed L7T4hChk KT4hBridge 'KC_P*' > $B/Makefile
ls $B/mods/*.lean | wc -l
date -u
make -f $B/Makefile -j12 -k all
echo "make rc=$?"
date -u
cp $B/logs/BUILD.txt $OUT/BUILD.txt
for m in KT4Cert L7T4 KT4hCert_P01 KT4hCert_P02 KT4hCert_P03 KT4hCert_P04 KT4hCert_P05 KT4hCert_P06 KT4hCert_P07 KT4hCert_P08 KT4hCert_P09 KT4hCert_P10 L7T4hC_P01 L7T4hC_P10; do
  cp $B/logs/$m.log $OUT/ 2>/dev/null
done
for f in $B/logs/*.log; do if awk '/error/{f=1} END{exit !f}' $f; then echo $f; fi; done > $OUT/errors.txt
echo DONE
