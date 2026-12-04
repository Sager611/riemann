#!/bin/bash
# edm6 E4: level-2 SOS for rank-6 vector colourings (Lemma RV) of the three alpha<=3 circulant survivors in R^6 (graph agent), crit8 code.
cd ~/riemann
O=Borsuk/agents/edm6/aws/e4
mkdir -p $O
export OMP_NUM_THREADS=1
C=Borsuk/agents/edm6/code
$PY $C/vc_sos_sym.py 23 1,2,3,4,8,11 6 1/6 1e-4 CLARABEL $O/vc_c23b_d6.npz > $O/vc_c23b_d6.out 2>&1 &
$PY $C/vc_sos_sym.py 22 1,2,3,4,7,11 6 1/6 1e-4 CLARABEL $O/vc_c22_2_d6.npz > $O/vc_c22_2_d6.out 2>&1 &
$PY $C/vc_sos_sym.py 22 1,2,3,5,10,11 6 1/6 1e-4 CLARABEL $O/vc_c22_4_d6.npz > $O/vc_c22_4_d6.out 2>&1 &
$PY $C/vc_sos_sym.py 23 1,2,3,4,8,11 6 1/6 1e-4 CLARABEL $O/vcSA_c23b_d6.npz SA > $O/vcSA_c23b_d6.out 2>&1 &
wait
