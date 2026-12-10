#!/bin/bash
# dbnrec3 regen_r8.sh: regenerate the .dat files of tranche 2's row-8 shells 00-05 (prep_end.py, same args as tranche 2's dorow), compare the prep.json line
# byte for byte with DBNRec2/logs (read-only), and copy those shells' prep.json/bb.out/unres.txt into DBNRec3/logs (finished inputs).
cd $(git rev-parse --show-toplevel)
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-1}" OPENBLAS_NUM_THREADS="${OPENBLAS_NUM_THREADS:-1}" MKL_NUM_THREADS="${MKL_NUM_THREADS:-1}" VECLIB_MAXIMUM_THREADS="${VECLIB_MAXIMUM_THREADS:-1}"
ARC=${RIEMANN_PATH_F821C12867:-input-f821c12867.json}
AFF=${RIEMANN_PATH_E74DCA769C:-input-e74dca769c.json}
O=Riemann/Deep/DBNRec2/logs; L=Riemann/Deep/DBNRec3/logs
us=(0 0.01 0.02 0.035 0.05 0.07 0.09)
for j in 0 1 2 3 4 5; do
  tag=r8_0$j; T=0.913695; [ $j = 0 ] && T=0.913118
  python-flint python3 Riemann/Deep/DBNRec3/code/prep_end.py $ARC $AFF 8 ${us[$j]} ${us[$((j+1))]} $T ${RIEMANN_PATH_6B58E1C21E:-input-6b58e1c21e-$tag} > ${RIEMANN_PATH_BA28DFBD29:-input-ba28dfbd29-$tag} 2> ${RIEMANN_PATH_64D4BB1B39:-input-64d4bb1b39-$tag}
  if [ "$(head -1 ${RIEMANN_PATH_BA28DFBD29:-input-ba28dfbd29-$tag})" = "$(head -1 $O/$tag.prep.json)" ]; then echo "$tag prep line IDENTICAL $(tail -1 ${RIEMANN_PATH_64D4BB1B39:-input-64d4bb1b39-$tag})"; else echo "$tag prep line DIFFERS"; fi
  cp $O/$tag.prep.json $O/$tag.bb.out $O/$tag.unres.txt $L/
done
