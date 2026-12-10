#!/bin/bash
# build the imported project modules (pplean, dpclean) one at a time
cd $(git rev-parse --show-toplevel)
for m in FinSum Model Liminf; do LINES_MAX=5 bash ${RIEMANN_PATH_4CF1C8B20B:-input-4cf1c8b20b.sh} $m Riemann/Deep/ExplorePointProc/Lean; done
for m in Params Gaps Tail Phi Step7 TheoremU DLam Hairpin Fine; do LINES_MAX=5 bash ${RIEMANN_PATH_4CF1C8B20B:-input-4cf1c8b20b.sh} $m Riemann/Deep/DPCUncond/Lean; done
echo DEPS-DONE
