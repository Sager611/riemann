cd Borsuk/agents/normal4
run() { S=$1; E=$2; SD=$3; B=$(basename $S .npy); O=aws/sat_${B}_e${E}_s${SD}; $PY saturate.py $S $O.npy $E 6000 $SD > $O.sat.json 2>&1; SCREEN=1 OUT=$O $PY xang.py $O.npy 60 > $O.ang.out 2>&1; }
( run sets/k6_s32.npy 0.09 5 ) &
( run sets/tstar15.npy 0.12 6; run sets/tstar15.npy 0.09 6 ) &
( $PY e1_net.py 160 aws/e1_net160.npy > aws/e1_net160.log 2>&1; SCREEN=1 OUT=aws/e1_net160 $PY xang.py aws/e1_net160.npy 60 > aws/e1_net160.ang.out 2>&1 ) &
wait; echo done