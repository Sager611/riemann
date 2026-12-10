#!/usr/bin/env bash
# Baseline vs averaged candidates on the same leaf; never traverse a grid.
set -euo pipefail
D=Borsuk/agents/xmid4
src=Borsuk/agents/t4dep
scratch=$(mktemp -d "$D/.probe.XXXXXX")
trap 'rm -rf -- "$scratch"' EXIT
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-1}" OPENBLAS_NUM_THREADS="${OPENBLAS_NUM_THREADS:-1}" VECLIB_MAXIMUM_THREADS="${VECLIB_MAXIMUM_THREADS:-1}" MallocLargeCache="${MallocLargeCache:-0}" UV_OFFLINE="${UV_OFFLINE:-1}"
unset T4PD_AVG T4PD_JOINT T4PD_EXTRA T4PD_CERT T4PD_DBG T4PD_DEBUG
export T4PD_R1=.3625
awk '/^  int allok = 1;/{n++; print "  { double v[] = {1, 95.0/256, -255.0/256, -57.0/256}; int ok = patch(0, 0, v, 0, 1.0/256, 7); printf(\"ONE PATCH %s\\n\", ok ? \"OK\" : \"FAIL\"); return ok ? 0 : 2; }"}1 END{if(n!=1) exit 1}' \
  "$src/t4pd.c" > "$scratch/probe.c"
awk 'NR == 1 {$4 = 1} 1' "$src/aws/band03625b/c04a.in" > "$scratch/in"
clang -O2 -o "$scratch/probe" "$scratch/probe.c" -lm
run() {
  bash -c 'exec "$1" < "$2"' _ "$scratch/probe" "$scratch/in"
}
if T4PD_CERT="$scratch/base" run; then
  printf '%s\n' 'Unexpected baseline acceptance' >&2
  exit 1
else
  test "$?" -eq 2
fi
T4PD_AVG=1 T4PD_CERT="$scratch/avg" run
expected=$(awk 'NR == 8 && /^T / {print}' "$D/patch_data.txt")
test -n "$expected"
for cert in base avg; do
  test "$(awk '/^T / {print}' "$scratch/$cert")" = "$expected"
done
