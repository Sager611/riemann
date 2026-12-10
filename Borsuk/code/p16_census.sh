#!/bin/bash
# census of sampled constant-width trees with contact witnesses: for each line "u d0 seed" in the list file, sample a
# configuration and run p16_cwtree (node budget NB); results appended to [local file]
cd $(git rev-parse --show-toplevel)
export MallocLargeCache="${MallocLargeCache:-0}" OMP_NUM_THREADS="${OMP_NUM_THREADS:-1}" VECLIB_MAXIMUM_THREADS="${VECLIB_MAXIMUM_THREADS:-1}"
LIST=$1; W=$2; N=$3; NB=$4
P="uv run --no-project --with numpy --with scipy --with python-sat python"
i=0
while read -r U D0 SD; do
  if (( i % N == W )); then
    CFG=$($P Borsuk/code/p16_config.py "$U" $D0 $SD 2>/dev/null | tail -1)
    if [[ "$CFG" == "{}" || -z "$CFG" ]]; then echo "{\"u\": $U, \"d0\": $D0, \"seed\": $SD, \"config\": \"none\"}" >> ${RIEMANN_PATH_4AA385455F:-input-4aa385455f.jsonl}
    else
      EX=$(echo "$CFG" | $P -c "import sys,json; print(json.dumps(json.load(sys.stdin)['extra']))")
      RHO=$(echo "$CFG" | $P -c "import sys,json; print(json.load(sys.stdin)['rho'])")
      INIT=$($P -c "import math; print('[[[0,0,0,1], %.6f, 0.5]]' % (1 - math.sqrt($RHO)))")
      OUT=$($P Borsuk/code/p16_cwtree.py "{\"u\":$U}" 5000 0.015 $NB $SD "$INIT" "$EX" 2>/dev/null | rg '^\{"done"' | tail -1)
      [[ -z "$OUT" ]] && OUT='"killed"'
      echo "{\"u\": $U, \"d0\": $D0, \"seed\": $SD, \"rho\": $RHO, \"result\": $OUT}" >> ${RIEMANN_PATH_4AA385455F:-input-4aa385455f.jsonl}
    fi
  fi
  i=$((i+1))
done < $LIST
