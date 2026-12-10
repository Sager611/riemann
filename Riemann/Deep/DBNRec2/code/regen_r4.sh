#!/bin/bash
# dbnrec2 regen_r4.sh: regenerate the .dat files of tranche 1's row-4 shells 00-05 (prep_end.py, same args) and compare the prep.json line byte for byte.
cd $(git rev-parse --show-toplevel)
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-1}" OPENBLAS_NUM_THREADS="${OPENBLAS_NUM_THREADS:-1}" MKL_NUM_THREADS="${MKL_NUM_THREADS:-1}" VECLIB_MAXIMUM_THREADS="${VECLIB_MAXIMUM_THREADS:-1}"
ARC=${RIEMANN_PATH_9CF9A4F7C9:-input-9cf9a4f7c9.json}
AFF=${RIEMANN_PATH_11F0E67475:-input-11f0e67475.json}
O=Riemann/Deep/DBNRec/logs; L=Riemann/Deep/DBNRec2/logs
us=(0 0.01 0.02 0.035 0.05 0.07 0.09)
for j in 0 1 2 3 4 5; do
  tag=r4_0$j; T=0.834173; [ $j = 0 ] && T=0.832387
  python-flint python3 Riemann/Deep/DBNRec2/code/prep_end.py $ARC $AFF 4 ${us[$j]} ${us[$((j+1))]} $T ${RIEMANN_PATH_7220093825:-input-7220093825-$tag} > ${RIEMANN_PATH_1428942EEE:-input-1428942eee-$tag} 2> ${RIEMANN_PATH_6B28509427:-input-6b28509427-$tag}
  if [ "$(head -1 ${RIEMANN_PATH_1428942EEE:-input-1428942eee-$tag})" = "$(head -1 $O/$tag.prep.json)" ]; then echo "$tag prep line IDENTICAL $(tail -1 ${RIEMANN_PATH_6B28509427:-input-6b28509427-$tag})"; else echo "$tag prep line DIFFERS"; fi
  cp $O/$tag.prep.json $O/$tag.bb.out $O/$tag.unres.txt $L/
done
