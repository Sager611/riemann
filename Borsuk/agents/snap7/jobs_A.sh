#!/bin/bash
# snap7 batch A: CEGAR-t (R^7, 8 colours). Row 3 at r = 1/3 (6 seeds) and the tops of rows 4..7 (regular-simplex contacts).
cd $(git rev-parse --show-toplevel)
O=Borsuk/agents/snap7/aws
C=Borsuk/agents/snap7/cegar8.py
for s in 1 2 3 4 5 6; do $PY $C 0.3333333333333333 tri 0.82 0.0025 600 $s $O/A_tri_s$s 60 > $O/A_tri_s$s.out 2>&1 & done
for s in 1 2; do $PY $C 0.375 simp4 0.80 0.0025 600 $s $O/A_s4_s$s 60 > $O/A_s4_s$s.out 2>&1 & done
$PY $C 0.4 simp5 0.80 0.0025 600 1 $O/A_s5_s1 60 > $O/A_s5_s1.out 2>&1 &
$PY $C 0.4166666666666667 simp6 0.80 0.0025 600 1 $O/A_s6_s1 60 > $O/A_s6_s1.out 2>&1 &
$PY $C 0.42857142857142855 simp7 0.80 0.0025 600 1 $O/A_s7_s1 60 > $O/A_s7_s1.out 2>&1 &
wait
