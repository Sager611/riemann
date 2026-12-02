cd Borsuk/agents/normal4
run() { S=$1; E=$2; SD=$3; B=$(basename $S .npy); O=aws/sat_${B}_e${E}_s${SD}; $PY saturate.py $S $O.npy $E 1500 $SD > $O.sat.json 2>&1; SCREEN=1 OUT=$O $PY xang.py $O.npy 60 > $O.ang.out 2>&1; }
( for S in aws/xadv_s32_X.npy aws/xadv_s21_X.npy aws/xadv_s31_X.npy; do run $S 0.25 1; run $S 0.18 1; done ) &
( for S in aws/xadv_s23_X.npy aws/xadv_s22_X.npy sets/tstar15.npy; do run $S 0.25 2; run $S 0.18 2; done ) &
( for S in sets/tstar_r333.npy sets/C15star.npy; do run $S 0.25 3; run $S 0.18 3; done; run aws/xadv_s32_X.npy 0.12 4 ) &
wait; echo done