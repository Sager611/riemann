#!/bin/bash
# snap7 batch D: row 5 near its top (decides whether row 6's complete reduction is barred: needs T*(5) >= 0.908248)
cd ~/riemann
pkill -f "B_tri_s12 " ; pkill -f "B_tri_s13 "
O=Borsuk/agents/snap7/aws
C=Borsuk/agents/snap7/cegar8.py
$PY $C 0.4 simp5 0.9 0.001 5000 21 $O/D_s5_warm 0 7 8 $O/B_s5_s2_final.npy > $O/D_s5_warm.out 2>&1 &
$PY $C 0.4 simp5 0.86 0.0025 4000 4 $O/D_s5_s4 60 > $O/D_s5_s4.out 2>&1 &
$PY $C 0.395 simp5 0.86 0.0025 3000 1 $O/D_s5r395_s1 60 > $O/D_s5r395_s1.out 2>&1 &
$PY $C 0.39 simp5 0.86 0.0025 3000 1 $O/D_s5r390_s1 60 > $O/D_s5r390_s1.out 2>&1 &
wait
