#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")/../../.."
A=Borsuk/agents/q10mix
tmp=$(mktemp -d "$A/.replay.XXXXXX")
trap 'rm -rf "$tmp"' EXIT
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MallocLargeCache=0 UV_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1
cap() { bash .scratch/memcap.sh 290 120 "$@"; }
py() { cap uv run --no-project --with numpy python -O "$@"; }
py "$A/barrier_check.py"
py "$A/deep_check.py"
py "$A/far090_fit.py" --fix-frame --write "$tmp/choice.json"
cmp "$A/far090_choice.json" "$tmp/choice.json"
py "$A/far090_fit.py" --rows "$tmp/points"
cap clang -std=c17 -O2 -Wall -Wextra -Wconversion -Wshadow -Wpedantic -Werror -o "$tmp/cover" "$A/far090_cover.c"
cap bash -c 'exec "$1" 980100000000000 < "$2"' -- "$tmp/cover" "$tmp/points"
