#!/bin/bash
# usage: bash Riemann/Deep/Gale7/Lean/audit/mk.sh Module -- compile Riemann/Deep/Gale7/Lean/Module.lean with lean -j1
# (LEAN_PATH = own olean dir + lake's LEAN_PATH), under the  / 1800 s review; oleans to [local file]
cd $(git rev-parse --show-toplevel)
O=$${RIEMANN_PATH_2B1E3A6F82:-input-2b1e3a6f82}
mkdir -p $O/Riemann/Deep/Gale7/Lean ${RIEMANN_PATH_37839DBCA7:-input-37839dbca7}
[ -s ${RIEMANN_PATH_B38D761783:-input-b38d761783.txt} ] || lake env printenv LEAN_PATH > ${RIEMANN_PATH_B38D761783:-input-b38d761783.txt}
m=$1
LOG=${RIEMANN_PATH_43CFA25580:-input-43cfa25580-$m}
LP=$(lake env printenv LEAN_PATH)
LEANBIN=${LEAN:-lean}
t0=$(date +%s)
LEAN_PATH="$O:$LP" /usr/bin/time -l $LEANBIN -j1 -o $O/Riemann/Deep/Gale7/Lean/$m.olean Riemann/Deep/Gale7/Lean/$m.lean > $LOG 2>&1
rc=$?
fp=$(rg -o "[0-9]+  peak memory footprint" $LOG | awk '{printf "%.0f", $1/1048576}')
echo "$(date -u +%H:%M) $m rc=$rc $(( $(date +%s) - t0 ))s footprint=${fp}MB $(rg -o 'memcap: peak [0-9]+ MB' $LOG)"
rg -v "deprecated|push_neg|^$" $LOG | rg "error|depends on axioms" | head -40
exit $rc
