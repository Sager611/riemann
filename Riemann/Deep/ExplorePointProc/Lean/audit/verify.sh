#!/bin/bash
# pplean final verification: compile every module in dependency order (one at a time), lean -j1 directly,
# under memcap  / 1800 s, with /usr/bin/time -l; writes oleans.
cd $(git rev-parse --show-toplevel)
O=${RIEMANN_PATH_FCD21767E4:-input-fcd21767e4}
LP="$O:$(lake env printenv LEAN_PATH)"
LEANBIN=${LEAN:-lean}
out=${RIEMANN_PATH_BCC842953D:-input-bcc842953d.log}; : > $out
for m in FinSum Model NoGood Theorem1 PL Herm Cert Liminf Final Check; do
  t0=$(date +%s)
  LEAN_PATH="$LP" /usr/bin/time -l $LEANBIN -j1 -o $O/Riemann/Deep/ExplorePointProc/Lean/$m.olean Riemann/Deep/ExplorePointProc/Lean/$m.lean > ${RIEMANN_PATH_4B89A0F637:-input-4b89a0f637-$m} 2>&1
  rc=$?
  pk=$(rg -o '[0-9]+  peak memory footprint' ${RIEMANN_PATH_4B89A0F637:-input-4b89a0f637-$m} | awk '{printf "%d", $1/1048576}')
  nw=$(rg -c '^Riemann.*warning' ${RIEMANN_PATH_4B89A0F637:-input-4b89a0f637-$m}); [ -z "$nw" ] && nw=0
  ne=$(rg -c '^Riemann.*error' ${RIEMANN_PATH_4B89A0F637:-input-4b89a0f637-$m}); [ -z "$ne" ] && ne=0
  mc=$(rg -o 'memcap: peak [0-9]+ MB' ${RIEMANN_PATH_4B89A0F637:-input-4b89a0f637-$m})
  ln=$(wc -l < Riemann/Deep/ExplorePointProc/Lean/$m.lean)
  echo "$m rc=$rc $(( $(date +%s) - t0 ))s footprint=$pk MiB, $mc, warnings=$nw errors=$ne lines=$ln" >> $out
done
cat $out
