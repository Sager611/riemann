#!/bin/bash
# agent kern: P7Pow kernel-checked modules + resume of the T4h' chain (fixed KT4hBridge) on the AWS box.
# Waits for the t4build make to finish, then runs make -j12 on the combined module directory.
K=$HOME/riemann/Borsuk/agents/kern
L7=$HOME/riemann/Borsuk/agents/lean7
B=$HOME/l7lean/kern
OUT=$K/aws/p7
export PATH=$HOME/.elan/bin:$PATH
PYB=python3
[ -n "$PY" ] && PYB=$PY
mkdir -p $OUT
while pgrep -f "make -f $B/Makefile" > /dev/null; do sleep 30; done
date -u
cp $K/src/KT4hBridge.lean $K/src/KP7Core.lean $K/src/KP7Bridge.lean $B/mods/
$PYB $K/gen_p7.py $L7/lk/mods/L7Pow.lean $B/mods 16 320
$PYB $K/mk_p7final.py $B/mods
$PYB $K/mk_p7split.py $B/mods $L7/lk/mods/L7Pow.lean
$PYB $K/mk_makefile.py $B/mods $B/logs $HOME/l7lean KQCore KP7Core KP_P7 KT4hBridge 'KT4hCert_*' 'L7T4hC_*' 'KC_P7_*' L7Powa KP7Bridge KA_P7 KP7Cert L7Pow > $B/Makefile
ls $B/mods/*.lean | wc -l
make -f $B/Makefile -j12 -k all
echo "make rc=$?"
date -u
cp $B/logs/BUILD.txt $OUT/BUILD.txt
for m in KT4Cert L7T4 KT4hBridge KT4hCert_P01 KT4hCert_P02 KT4hCert_P03 KT4hCert_P04 KT4hCert_P05 KT4hCert_P06 KT4hCert_P07 KT4hCert_P08 KT4hCert_P09 KT4hCert_P10 L7T4hC_P01 L7T4hC_P02 L7T4hC_P03 L7T4hC_P04 L7T4hC_P05 L7T4hC_P06 L7T4hC_P07 L7T4hC_P08 L7T4hC_P09 L7T4hC_P10 KP7Bridge KA_P7 KP7Cert L7Pow; do
  cp $B/logs/$m.log $OUT/ 2>/dev/null
done
for f in $B/logs/*.log; do if awk '/error/{f=1} END{exit !f}' $f; then echo $f; fi; done > $OUT/errors.txt
echo DONE
