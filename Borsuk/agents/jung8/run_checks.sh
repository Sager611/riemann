#!/usr/bin/env bash
# jung8: reproduce every certificate (fail-closed). Run from the repo root: bash Borsuk/agents/jung8/run_checks.sh
set -euo pipefail
cd "$(git rev-parse --show-toplevel)"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-1}" OPENBLAS_NUM_THREADS="${OPENBLAS_NUM_THREADS:-1}" VECLIB_MAXIMUM_THREADS="${VECLIB_MAXIMUM_THREADS:-1}" MallocLargeCache="${MallocLargeCache:-0}" UV_OFFLINE="${UV_OFFLINE:-1}"
J=Borsuk/agents/jung8
run() { "$@"; }
echo "== Theorem A(n) margin |x-y|^2 < 1 - 1/(4N), n = 4..7 (R8.md side remark; Lemma H case 2 uses n = 7)"
for n in 4 5 6 7; do run uv run --no-project python $J/cert_phi_m.py $n 1 2; done
echo "== Lemma H case 3, sigma0 = 87/800 (tau = 29/200)"
run uv run --no-project python $J/cert_H3.py 29 200 46
echo "== exact two-sided pools: whole unit graph 9-colourable with V precoloured"
run uv run --no-project python $J/sat/poolF.py
run uv run --no-project --with python-sat python $J/sat/fullcol.py $J/sat/poolF.json
run uv run --no-project --with numpy python $J/sat/pool3.py
run uv run --no-project --with python-sat python $J/sat/fullcol.py $J/sat/pool3.json
run uv run --no-project python $J/sat/slim.py $J/sat/pool3.json
echo "ALL CHECKS PASSED"
