#!/bin/bash
# snap7 batch G: push T*(4, 3/8) (top of row 4) past 0.8966 (best normal-line homothety threshold for row 5 -> 4)
cd $(git rev-parse --show-toplevel)
O=Borsuk/agents/snap7/aws
C=Borsuk/agents/snap7/cegar8.py
$PY $C 0.375 simp4 0.8955 0.001 5000 31 $O/G_s4_warm 0 7 8 $O/B_s4_s3_final.npy > $O/G_s4_warm.out 2>&1 &
$PY $C 0.375 simp4 0.86 0.0025 4000 5 $O/G_s4_s5 60 > $O/G_s4_s5.out 2>&1 &
wait
