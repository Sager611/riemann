#!/bin/bash
# sunlean clean rebuild of all compiled modules, in dependency order, one at a time (memcap ).
cd $(git rev-parse --show-toplevel)
rm -rf ${RIEMANN_PATH_62F5B5517C:-input-62f5b5517c}
for m in Graph Arith Prop4 Defs Sieve CaseA1 TheoremA Small Cycles Cycles9 CheckA CheckS FFCoreC; do
  LINES_MAX=40 bash ${RIEMANN_PATH_B2B07D92D9:-input-b2b07d92d9.sh} $m || echo "FAILED $m"
done
echo DONE
