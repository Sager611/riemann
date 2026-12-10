#!/bin/bash
# band-B per-slice pilot on remote: tune rule, then V-pilot (agent dr5).  Usage: slice_pilotB.sh T0 T1
T0=$1; T1=$2; D=Borsuk/agents/dr5; mkdir -p $D/aws/pilotB; export DR5_BAND=B
$PY $D/tune_rule.py $T0 $T1 $D/out/aggB_${T0}_${T1}.npz 160 1 $D/aws/pilotB/tune_${T0}_${T1}.json > $D/aws/pilotB/tune_${T0}_${T1}.log 2>&1
X=$($PY -c "import json; print(','.join(str(v) for v in json.load(open('$D/aws/pilotB/tune_${T0}_${T1}.json'))['x']))")
$PY $D/slice_run.py $T0 $T1 $D/out/aggB_${T0}_${T1}.npz $X v 0,1,2,3,4 24 1 x > $D/aws/pilotB/v_${T0}_${T1}.json 2>&1
