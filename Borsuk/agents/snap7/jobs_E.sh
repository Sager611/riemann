#!/bin/bash
# snap7 batch E: independent re-check of the row-3 certificate; stop redundant runs; transfer probes (n = 5, 6, 8) at row tops
cd $(git rev-parse --show-toplevel)
pkill -f "A_tri_s2 " ; pkill -f "B_tri_s14 " ; pkill -f "cert_row3_08550.json"
O=Borsuk/agents/snap7/aws
C=Borsuk/agents/snap7/cegar8.py
$PY Borsuk/agents/snap7/cert8.py check $O/cert_row3_08550_sb.json > $O/check_row3_08550_sb.txt 2>&1 &
# n = 8 (9 colours): tops of rows 7 and 8 (and 6): decide the n = 8 analogue of the top-row tests
$PY $C 0.42857142857142855 simp7 0.84 0.0025 2000 1 $O/E8_s7 60 8 9 > $O/E8_s7.out 2>&1 &
$PY $C 0.4375 simp8 0.84 0.0025 2000 1 $O/E8_s8 60 8 9 > $O/E8_s8.out 2>&1 &
# n = 5 (6 colours): tops of rows 3, 4, 5
$PY $C 0.3333333333333333 tri 0.80 0.0025 1500 1 $O/E5_s3 60 5 6 > $O/E5_s3.out 2>&1 &
$PY $C 0.375 simp4 0.82 0.0025 1500 1 $O/E5_s4 60 5 6 > $O/E5_s4.out 2>&1 &
wait
