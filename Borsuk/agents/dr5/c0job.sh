#!/bin/bash
# c0job.sh: merge the 4 facet trees of slice [0, 0.26] cell 0 and check them exactly with D and with D'' (agent dr5)
D=Borsuk/agents/dr5; PY=${PY:-${RIEMANN_PATH_DDC3024D91:-input-ddc3024d91-$HOME}}; export OMP_NUM_THREADS="${OMP_NUM_THREADS:-1}" OPENBLAS_NUM_THREADS="${OPENBLAS_NUM_THREADS:-1}"
$PY $D/merge_facets.py $D/aws/trees/tree_0_0.26_c0.pkl $D/aws/treesF/tree_0_0.26_c0_f0.pkl $D/aws/treesF/tree_0_0.26_c0_f2.pkl $D/aws/treesF/tree_0_0.26_c0_f4.pkl $D/aws/treesF/tree_0_0.26_c0_f6.pkl > $D/aws/treesF/merge.log 2>&1 || exit 1
$PY $D/tree_check.py $D/aws/trees/tree_0_0.26_c0.pkl $D/out/agg_0_0.26.npz > $D/aws/tchk/0_0.26_c0.out 2>&1 &
mkdir -p $D/aws/treesD $D/aws/tchkD
DR5_DNUM=813717991675 $PY $D/tree_rebase.py $D/aws/trees/tree_0_0.26_c0.pkl $D/out/agg_0_0.26.npz $D/aws/treesD/tree_0_0.26_c0.pkl > $D/aws/treesD/tree_0_0.26_c0.log 2>&1 && DR5_DNUM=813717991675 $PY $D/tree_check.py $D/aws/treesD/tree_0_0.26_c0.pkl $D/out/agg_0_0.26.npz > $D/aws/tchkD/0_0.26_c0.out 2>&1 &
wait
