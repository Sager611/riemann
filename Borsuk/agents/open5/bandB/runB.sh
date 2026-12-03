#!/bin/bash
# runB.sh — band-B queue runner on the AWS box (agent open5). Copies dr5's finished band-B outputs (skip work), then 3 passes of
# qB5.txt with 12 workers (pass 2/3 pick up cell-0 merges whose facet runs finished in pass 1).
DR=Borsuk/agents/dr5; DO=Borsuk/agents/open5/aws/bandB
mkdir -p $DO/treesB2 $DO/certB
cp -n $DR/aws/treesB2/*.pkl $DO/treesB2/ 2>/dev/null
for f in $DR/aws/certB/DR5TREE_*.ok; do b=${f%.ok}; cp -n $b.txt $b.ok $DO/certB/ 2>/dev/null; done
for f in $DR/aws/certB/DR5COVER_*.done; do b=${f%.done}; cp -n $b $b.done $DO/certB/ 2>/dev/null; done
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
for pass in 1 2 3; do
  rm -rf $DO/locks; echo "pass $pass start $(date -u)"
  sed "s#\$PY#$PY#g" Borsuk/agents/open5/bandB/qB5.txt | xargs -d '\n' -P 12 -I{} bash -c {}
  echo "pass $pass end $(date -u): ok $(ls $DO/certB/*.ok 2>/dev/null | wc -l) / 75 trees, done $(ls $DO/certB/*.done 2>/dev/null | wc -l) / 105 cover parts"
done
