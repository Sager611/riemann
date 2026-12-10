#!/bin/bash
# dpcblean final verification: every module in dependency order, one at a time, lean -j1 directly,
# memcap  / 1800 s, /usr/bin/time -l; pplean's FinSum, Model, Liminf and dpclean's modules first (imported, unmodified).
cd $(git rev-parse --show-toplevel)
out=${RIEMANN_PATH_FFEAD2D4C1:-input-ffead2d4c1.log}; : > $out
rm -rf ${RIEMANN_PATH_DFA0666049:-input-dfa0666049}; mkdir -p ${RIEMANN_PATH_DFA0666049:-input-dfa0666049}
for m in FinSum Model Liminf; do
  LINES_MAX=5 bash ${RIEMANN_PATH_4CF1C8B20B:-input-4cf1c8b20b.sh} $m Riemann/Deep/ExplorePointProc/Lean >> $out 2>&1
done
for m in Params Gaps Tail Phi Step7 TheoremU DLam Hairpin Fine; do
  LINES_MAX=5 bash ${RIEMANN_PATH_4CF1C8B20B:-input-4cf1c8b20b.sh} $m Riemann/Deep/DPCUncond/Lean >> $out 2>&1
done
for m in ParamsB Rpow Step7B HairpinB SumB DLamB TheoremUB FinalB LemmaZ LemmaM LemmaM4 LemmaM3 FineB LemmaZ2 LemmaZW CheckB WiredB; do
  LINES_MAX=200 bash ${RIEMANN_PATH_4CF1C8B20B:-input-4cf1c8b20b.sh} $m >> $out 2>&1
done
echo VERIFY-DONE >> $out

