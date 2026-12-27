#!/usr/bin/env bash
# Run from the repository root. Arguments, if any, prefix the Lean commands.
# FROM and THROUGH select inclusive module boundaries for resuming a replay.
set -eo pipefail
a=Borsuk/agents
d=$a/borsuklean4
out=$d/out
mkdir -p "$out"
export LEAN_PATH="$PWD/$out"
prefix=("$@")
run() { "${prefix[@]}" lake env "$@"; }

# Match the five interface definitions without importing old unrelated proofs.
awk 'NR==31||NR==40||NR==46||NR==47||NR>=885&&NR<=887||NR>=898&&NR<=899' \
  "$a/lean6/Route6.lean" | diff -u - <(awk 'NR>=7&&NR<=15' "$d/RouteSignature.lean")

from=${FROM:-HalfCircle}
through=${THROUGH:-Plug}
build() {
  local name=$1 source=${2:-$d}
  local flags=()
  if [[ -n $from ]]; then
    [[ $name == "$from" ]] || return 0
    from=
  fi
  if [[ ${FAST:-0} == 1 ]]; then
    case "$name" in
      Checker) flags=(-c "$out/Checker.c") ;;
      OK*) flags=("--plugin=$PWD/$out/libChecker.dylib") ;;
    esac
  fi
  echo "== $name"
  run lean -j 1 -DwarningAsError=true -R "$source" "${flags[@]}" \
    -o "$out/$name.olean" "$source/$name.lean"
  if [[ $name == Checker && ${FAST:-0} == 1 ]]; then
    run leanc -O3 -DLEAN_EXPORTING -fPIC -shared -o "$out/libChecker.dylib" "$out/Checker.c"
  fi
  if [[ $name == "$through" ]]; then echo "Verified through $name"; exit 0; fi
}
build HalfCircle "$a/borsukhalf4"
build Endpoint "$a/borsukphases4"
for m in Terms RouteSignature Geometry One Mix Two Path Normalize Edge Finite \
         Checker Box Polar Factor Bisect Search Bounds Cut Rows Table Levels \
         OK{0..11} OSI Space Uniform Frame Contact Peel Arc Force Gap Tangent \
         Normal First Atlas Pack Sparse Reduce Core Local Chain Conflict Span \
         Bits Slide Route Switch Tail Outside Final Plug; do
  build "$m"
done
echo "Invalid replay boundary" >&2
exit 1
