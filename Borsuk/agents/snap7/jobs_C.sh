#!/bin/bash
# snap7 certification batch C (exact sets from CEGAR levels; kissat DRAT + drat-trim on the 8-core, value-precedence SB)
cd $(git rev-parse --show-toplevel)
A=Borsuk/agents/snap7/aws
C=Borsuk/agents/snap7/cert8.py
$PY $C build $A/A_tri_s2_t0.8550.npy 1/3 3 0.8550 $A/cert_row3_08550_sb.json --kcore --sb > $A/cert_row3_08550_sb.txt 2>&1 &
$PY $C build $A/A_tri_s2_t0.8550.npy 1/3 3 0.8550 $A/cert_row3_08550.json --kcore > $A/cert_row3_08550.txt 2>&1 &
$PY $C build $A/B_tri_s11_t0.8700.npy 1/3 3 0.8700 $A/cert_row3_08700_sb.json --kcore --sb > $A/cert_row3_08700_sb.txt 2>&1 &
wait
