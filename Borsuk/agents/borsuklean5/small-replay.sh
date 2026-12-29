#!/usr/bin/env bash
# Run after the large-radius check, passing its fresh output directory.
set -euo pipefail
out=$(cd "$1" && pwd)
shift
cd "$(dirname "$0")/../../.."
d=Borsuk/agents/borsuklean5
test -s "$out/Finish.olean"
(cd "$d" && shasum -a 256 -c SMALL_SHA256SUMS >/dev/null)
export LEAN_PATH="$out" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
check() {
  local name=$1
  shift
  echo "== $name"
  local flags=()
  case "$name" in
    SmallCode|MatrixCode) flags=(-c "$out/$name.c");;
    Piece[0-9]*|SmallFinish) flags=(--plugin="$out/libMatrixCode.$suffix");;
  esac
  "$@" lake env lean -j 1 -DwarningAsError=true -R "$d" -o "$out/$name.olean" ${flags[@]+"${flags[@]}"} "$d/$name.lean" |
    tee "$out/$name.log"
}
suffix=so
if [[ $(uname) == Darwin ]]; then suffix=dylib; fi
check SmallCode "$@"
check MatrixCode "$@"
lake env leanc -O3 -DLEAN_EXPORTING -fPIC -shared -o "$out/libMatrixCode.$suffix" \
  "$out/SmallCode.c" "$out/MatrixCode.c"
for m in Traverse Schur SmallI BoxLogic Narrow Trim Ratios Direction Radius \
  Block BlockSum TreeBound BlockForm Residual Unsat DistanceTest SmallLeaves Angles Numbers \
  SmallDist Turning Symmetry Circle Slide Averaging Simplex Pressure Shape OrderPairs Chart \
  Radial Compact Pairs ChartSwap Orbit Labelling OpenRanges Piece{0..35} Pieces SmallFinish; do
  check "$m" "$@"
done
awk '/depends on axioms:/{p=$1} /native_decide/{n[p]++} /sorryAx/{bad=1}
  END{exit bad || n["\047Settle4.small_radius\047"] != 38 ||
                  n["\047Settle4.middle_reduction\047"] != 157}' "$out/SmallFinish.log"
echo "Verified small radius and middle reduction. Axioms: $out/SmallFinish.log"
