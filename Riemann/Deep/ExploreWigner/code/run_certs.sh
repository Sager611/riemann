#!/bin/bash
# run_certs.sh (analysis): lower-bound certificates (cert_simple_b.py, Chekmachev lattice minorant + Woodbury + Cholesky, rigorous scan),
# one process at a time, each under [local file] ; appends to logs/certs.jsonl. Run from the repo root: bash <this> <listfile>
# List lines: label | env | c sector eps bits
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-1}" OPENBLAS_NUM_THREADS="${OPENBLAS_NUM_THREADS:-1}" MKL_NUM_THREADS="${MKL_NUM_THREADS:-1}" VECLIB_MAXIMUM_THREADS="${VECLIB_MAXIMUM_THREADS:-1}"
export WZ_RSCAN=$${RIEMANN_PATH_FC6CF7733B:-input-fc6cf7733b} WZ_SCAN=$${RIEMANN_PATH_3D379AA7B5:-input-3d379aa7b5}
mkdir -p ${RIEMANN_PATH_F59C8B679F:-input-f59c8b679f}
D=Riemann/Deep/ExploreWigner
while IFS='|' read -r label envx args; do
  [ -z "$label" ] && continue
  ( env $envx /usr/bin/time -l python-flint --with numpy --with mpmath python3 $D/code/cert_simple_b.py $args > ${RIEMANN_PATH_31351321D5:-input-31351321d5.json} ) 2> ${RIEMANN_PATH_A8336A2367:-input-a8336a2367.txt}
  L=$(tail -1 ${RIEMANN_PATH_31351321D5:-input-31351321d5.json}); M=$(rg -o 'memcap: peak [0-9]+ MB' ${RIEMANN_PATH_A8336A2367:-input-a8336a2367.txt} | head -1)
  R=$(rg 'maximum resident' ${RIEMANN_PATH_A8336A2367:-input-a8336a2367.txt} | awk '{print int($1/1048576)}')
  [ -z "$L" ] && L='null'
  [ -z "$R" ] && R=0
  echo "{\"label\": \"$label\", \"memcap\": \"$M\", \"rss_mb\": $R, \"res\": $L}" >> $D/logs/certs.jsonl
  echo "$label: $(echo "$L" | rg -o '"rigorous": [a-z]+|"margin": "[^"]*"|"times": \[[^]]*\]' | tr '\n' ' ') $M rss $R"
done < "$1"
