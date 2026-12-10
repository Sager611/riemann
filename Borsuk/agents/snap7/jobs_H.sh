#!/bin/bash
# snap7 batch H: best homothety (SNAP+) ratio lam+ for regular contact simplices, several (m, k, r). Numerical.
cd $(git rev-parse --show-toplevel)
pkill -f "D_s5r395_s1 " ; pkill -f "D_s5r390_s1 " ; pkill -f "E8_s7 " ; pkill -f "E8_s8 " ; pkill -f "D_s5_s4 "
O=Borsuk/agents/snap7/aws
S=Borsuk/agents/snap7/snapplus3.py
$PY $S 4 3 0.29 > $O/H_4_3_029.json 2>&1 &
$PY $S 4 3 0.32 > $O/H_4_3_032.json 2>&1 &
$PY $S 4 3 0.35 > $O/H_4_3_035.json 2>&1 &
$PY $S 5 4 0.34 > $O/H_5_4_034.json 2>&1 &
$PY $S 5 4 0.4 > $O/H_5_4_040.json 2>&1 &
$PY $S 6 5 5/12 > $O/H_6_5_top.json 2>&1 &
$PY $S 7 6 3/7 > $O/H_7_6_top.json 2>&1 &
wait
