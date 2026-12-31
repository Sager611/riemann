#!/bin/bash
set -eu
cd "$(dirname "$0")"
mkdir -p work
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MallocLargeCache=0 UV_OFFLINE=1
# Resolve the local interpreter before the cohort starts, then drop the wrapper.
py="$(uv run --no-project --with numpy python -B interpreter.py)"
exec "$py" -B detach.py
