#!/bin/bash
# snap7 batch F: certificates at the tops of rows 6 and 7 (floors for any rule; compounding test needs T*(6) >= 0.86078)
cd $(git rev-parse --show-toplevel)
A=Borsuk/agents/snap7/aws
C=Borsuk/agents/snap7/cert8.py
$PY $C build $A/A_s6_s1_t0.8775.npy 5/12 6 0.8775 $A/cert_row6_08775_sb.json --kcore --sb > $A/cert_row6_08775_sb.txt 2>&1 &
$PY $C build $A/A_s7_s1_t0.8750.npy 3/7 7 0.8750 $A/cert_row7_08750_sb.json --kcore --sb > $A/cert_row7_08750_sb.txt 2>&1 &
wait
