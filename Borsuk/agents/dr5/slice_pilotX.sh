#!/bin/bash
# per-slice pilot for band X (B, C, ...) on remote: tune rule, then V-pilot (agent dr5).  Usage: slice_pilotX.sh BAND T0 T1
X0=$1; T0=$2; T1=$3; D=Borsuk/agents/dr5; mkdir -p $D/aws/pilot$X0; export DR5_BAND=$X0
$PY $D/tune_rule.py $T0 $T1 $D/out/agg${X0}_${T0}_${T1}.npz 160 1 $D/aws/pilot$X0/tune_${T0}_${T1}.json > $D/aws/pilot$X0/tune_${T0}_${T1}.log 2>&1
X=$($PY -c "import json; print(','.join(str(v) for v in json.load(open('$D/aws/pilot$X0/tune_${T0}_${T1}.json'))['x']))")
$PY $D/slice_run.py $T0 $T1 $D/out/agg${X0}_${T0}_${T1}.npz $X v 0,1,2,3,4 24 1 x > $D/aws/pilot$X0/v_${T0}_${T1}.json 2>&1
