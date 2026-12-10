#!/bin/bash
# per-slice pilot on remote: tune rule, then V-pilot (agent dr5).  Usage: slice_pilot.sh T0 T1
T0=$1; T1=$2; D=Borsuk/agents/dr5; mkdir -p $D/aws/pilot
$PY $D/tune_rule.py $T0 $T1 $D/out/agg_${T0}_${T1}.npz 160 1 $D/aws/pilot/tune_${T0}_${T1}.json > $D/aws/pilot/tune_${T0}_${T1}.log 2>&1
X=$($PY -c "import json; print(','.join(str(v) for v in json.load(open('$D/aws/pilot/tune_${T0}_${T1}.json'))['x']))")
$PY $D/slice_run.py $T0 $T1 $D/out/agg_${T0}_${T1}.npz $X v 0,1,2,3,4 24 1 x > $D/aws/pilot/v_${T0}_${T1}.json 2>&1
