#!/bin/bash
# From the repo root. Writes only below leantr/.
set -euo pipefail
d=Borsuk/agents/leantr
s="$d/.scratch"
mkdir -p "$s"
export LEAN_PATH="$s" OMP_NUM_THREADS="${OMP_NUM_THREADS:-1}" OPENBLAS_NUM_THREADS="${OPENBLAS_NUM_THREADS:-1}" VECLIB_MAXIMUM_THREADS="${VECLIB_MAXIMUM_THREADS:-1}" MallocLargeCache="${MallocLargeCache:-0}" UV_OFFLINE="${UV_OFFLINE:-1}"
run() {
  printf '+ bash ${RIEMANN_PATH_E3929359E8:-input-e3929359e8.sh} -- lake env lean'
  printf ' %q' "$@"
  printf '\n'
  bash ${RIEMANN_PATH_E3929359E8:-input-e3929359e8.sh} -- lake env lean "$@"
}
{
  date -u '+%Y-%m-%d %H:%M:%S UTC'
  run --version
  printf 'Mathlib '
  git -C .lake/packages/mathlib rev-parse --short=10 HEAD
  cp Borsuk/agents/lean6/Route6.lean "$s/L7Route.lean"
  run -j 1 -o "$s/FiniteMargin.olean" Borsuk/agents/crux3/lean/FiniteMargin.lean
  run -j 1 -o "$s/L7Route.olean" "$s/L7Route.lean"
  run -j 1 -DwarningAsError=true -o "$s/Alignment.olean" "$d/Alignment.lean"
  run -j 1 -DwarningAsError=true -o "$s/Transfer.olean" "$d/Transfer.lean"
  run -j 1 -DwarningAsError=true "$d/Integration.lean"
} > "$d/BUILD.log" 2>&1
rg "^'Open3Transfer\..*' (depends on axioms:|does not depend on any axioms)" "$d/BUILD.log" > "$d/AXIOMS.txt"
