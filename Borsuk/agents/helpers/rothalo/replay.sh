#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
export TMPDIR="$PWD" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MallocLargeCache=0 UV_OFFLINE=1
cap() {
  if [[ -n "${CAP_WRAPPER:-}" ]]; then
    bash "$CAP_WRAPPER" 290 "${CAP_SECONDS:-300}" "$@"
  else
    "$@"
  fi
}
e=${1:-1/10000}; t=${2:-1/900}; d=${3:-18}
[[ "$d" =~ ^(18|19|20)$ ]] || exit 2
trap 'rm -f -- generate.py integral.cpp tiles.txt integral sums.log' EXIT
patch -s -o generate.py ../rotwide/generate.py generate.patch
patch -s -o integral.cpp ../rotwide/integral.cpp integral.patch
cap clang++ -std=c++20 -O3 -fno-fast-math -ffp-contract=off -Wall -Wextra -Werror integral.cpp -o integral
cap python3 -IB generate.py "$e" "$t"
rc=0
cap ./integral 0 "$d" "$((1<<d))" "$d" >sums.log || rc=$?
awk '1' sums.log
(( rc == 0 )) || exit "$rc"
cap python3 -IB check.py sums.log "$d" "$e" "$t"
