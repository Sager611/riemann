#!/bin/bash
# snap7 batch B: restart row-3 runs at a lower start (t0 = 0.78); longer runs at the tops of rows 4..7.
cd $(git rev-parse --show-toplevel)
pkill -f "A_tri_s1 " ; pkill -f "A_tri_s3 " ; pkill -f "A_tri_s4 " ; pkill -f "A_tri_s5 "
O=Borsuk/agents/snap7/aws
C=Borsuk/agents/snap7/cegar8.py
for s in 11 12 13 14; do $PY $C 0.3333333333333333 tri 0.78 0.0025 1500 $s $O/B_tri_s$s 60 > $O/B_tri_s$s.out 2>&1 & done
for s in 2 3; do $PY $C 0.4 simp5 0.86 0.0025 2000 $s $O/B_s5_s$s 60 > $O/B_s5_s$s.out 2>&1 & done
$PY $C 0.4166666666666667 simp6 0.84 0.0025 2000 2 $O/B_s6_s2 60 > $O/B_s6_s2.out 2>&1 &
$PY $C 0.42857142857142855 simp7 0.84 0.0025 2000 2 $O/B_s7_s2 60 > $O/B_s7_s2.out 2>&1 &
$PY $C 0.375 simp4 0.85 0.0025 1500 3 $O/B_s4_s3 60 > $O/B_s4_s3.out 2>&1 &
wait
