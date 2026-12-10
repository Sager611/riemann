#!/bin/bash
# Clean rebuild of Riemann/Deep/PrefixRev/Lean in dependency order, one module at a time, under memcap .
cd $(git rev-parse --show-toplevel)
rm -rf ${RIEMANN_PATH_70B3222AEF:-input-70b3222aef}
for m in Defs CycleA CycleB CycleC Parity IsCycleP Small BlocksA BlocksB Main PrimA PrimB1 PrimB2 Jones Orbits CheckA CheckB; do
  bash ${RIEMANN_PATH_7DF450A6A6:-input-7df450a6a6.sh} $m 1800 3
done
echo "axiom lines (std): $(rg -c 'depends on axioms: \[propext, Classical.choice, Quot.sound\]|depends on axioms: \[propext, Quot.sound\]' ${RIEMANN_PATH_2FD0E6E5DE:-input-2fd0e6e5de.log} ${RIEMANN_PATH_3FA31D1E5E:-input-3fa31d1e5e.log} | tr '\n' ' ')"
echo "nonstd axiom lines: $(rg 'depends on axioms' ${RIEMANN_PATH_2FD0E6E5DE:-input-2fd0e6e5de.log} ${RIEMANN_PATH_3FA31D1E5E:-input-3fa31d1e5e.log} | rg -v 'propext, Classical.choice, Quot.sound\]|propext, Quot.sound\]' | wc -l)"
echo "errors: $(rg -c 'error' ${RIEMANN_PATH_F5D567B28C:-input-f5d567b28c.log} | rg -v ':0$' | tr '\n' ' ')"
echo VERIFY_DONE
