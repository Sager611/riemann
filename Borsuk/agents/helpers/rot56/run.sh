#!/bin/bash
set -euo pipefail
root=$(cd "$(dirname "$0")/../../../.." && pwd)
cd "$root"
d=Borsuk/agents/helpers/rot56
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MallocLargeCache=0
export TMPDIR="$root/$d/build" UV_CACHE_DIR="$root/$d/build/uv" UV_OFFLINE="${UV_OFFLINE:-1}" UV_PYTHON_DOWNLOADS=never
export PYTHONDONTWRITEBYTECODE=1
mkdir -p "$TMPDIR"
limited() {
    local seconds=$1
    shift
    if [[ -n ${BORSUK_MEMCAP:-} ]]; then
        bash "$BORSUK_MEMCAP" 290 "$seconds" "$@"
    else
        "$@"
    fi
}
if [[ ${1:-} == build ]]; then
    for n in 5 6; do
        limited 120 "${CXX:-c++}" -std=c++20 -Wall -Wextra -Wpedantic -Wshadow -Werror -O3 -fPIC -shared -DN_DIM="$n" "$d/fan.cpp" "$d/pair.cpp" -o "$d/build/fan$n.so"
    done
    exit
fi
limited 1500 uv run --no-project --with numpy python -B "$d/run.py" "$@"
