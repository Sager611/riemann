#!/bin/bash
# usage (repo root): bash Riemann/Deep/LeanPrefix/tools/mk.sh Mod [Mod ...]
# Compiles Riemann/Deep/LeanPrefix/<Mod>.lean one at a time (lake env lean --threads=1) under
# [local file]; writes the .olean to .lake/build/lib/lean; log in [local path]<Mod>.log.
cd $(git rev-parse --show-toplevel)
mkdir -p .lake/build/lib/lean/Riemann/Deep/LeanPrefix ${TMPDIR:-$(python3 -c 'import tempfile; print(tempfile.gettempdir())')}/lp/logs
for M in "$@"; do
  src=Riemann/Deep/LeanPrefix/$M.lean
  out=.lake/build/lib/lean/Riemann/Deep/LeanPrefix/$M.olean
  s=$SECONDS
  bash ${RIEMANN_PATH_E3929359E8:-input-e3929359e8.sh} -- lake env lean --threads=1 -D autoImplicit=false -D relaxedAutoImplicit=false -o "$out" "$src" > ${TMPDIR:-$(python3 -c 'import tempfile; print(tempfile.gettempdir())')}/lp/logs/$M.log 2>&1
  rc=$?
  echo "$M rc=$rc $((SECONDS - s))s $(rg -o 'memcap: .*' ${TMPDIR:-$(python3 -c 'import tempfile; print(tempfile.gettempdir())')}/lp/logs/$M.log | tail -1)"
  if [ $rc -ne 0 ]; then rg -v '^memcap' ${TMPDIR:-$(python3 -c 'import tempfile; print(tempfile.gettempdir())')}/lp/logs/$M.log | head -80; exit $rc; fi
done
