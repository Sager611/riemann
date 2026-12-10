#!/bin/bash
# vpilotB2.sh FIRST LAST: V-pilot of the band-B rules (rules_B.json) on the enlarged polytopes aggB2 (agent dr5); local, sequential
cd $(git rev-parse --show-toplevel)
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-1}" OPENBLAS_NUM_THREADS="${OPENBLAS_NUM_THREADS:-1}" VECLIB_MAXIMUM_THREADS="${VECLIB_MAXIMUM_THREADS:-1}" MallocLargeCache="${MallocLargeCache:-0}" UV_OFFLINE="${UV_OFFLINE:-1}" DR5_BAND=B
SL=('0 0.26' '0.26 0.3' '0.3 0.34' '0.34 0.38' '0.38 0.42' '0.42 0.46' '0.46 0.5' '0.5 0.54' '0.54 0.58' '0.58 0.62' '0.62 0.66' '0.66 0.7' '0.7 0.74' '0.74 0.78' '0.78 0.92')
mkdir -p Borsuk/agents/dr5/out/vB2
for j in $(seq $1 $2); do
  set -- ${SL[$j]}; R=$(uv run --no-project python -c "import json; print(','.join(str(v) for v in json.load(open('Borsuk/agents/dr5/rules_B.json'))['$1 $2']))")
  python Borsuk/agents/dr5/slice_run.py $1 $2 Borsuk/agents/dr5/out/aggB2_$1_$2.npz $R v 0,1,2,3,4 24 1 x > Borsuk/agents/dr5/out/vB2/v_$1_$2.json 2>&1
done
