#!/usr/bin/env bash
# Run in the repository. Optional command prefix, e.g. a local resource limiter.
set -euo pipefail
cd "$(dirname "$0")/../../.."
d=Borsuk/agents/borsuklean5
modules=(Width Completion Balanced Parameters Triple Route6
  CutCode Distance Poly Crossing Hom Clip BoxHull Estimate Tangent Order Label
  Row{0..50} Checked Sym Words Mean Scores Coefficients Envelope Bill{0..50}
  Analytic Scalar Functional Expansion Decode Products Reduction Horizontal
  Budget Operators Diagonal Gram Shift Permute Model Rule LocalMap Anchor Four
  Light Face Signed DiagonalLoss BoxCase Rise Cash Cap Axis Vertical Shifted
  High{0..14} Intervals Choose Grid Finish)

if [[ ${1:-} == --inputs ]]; then
  printf '%s\n' replay.sh route.py ../lean6/Route6.lean
  for m in "${modules[@]}"; do [[ $m == Route6 ]] || echo "$m.lean"; done
  exit
fi
(cd "$d" && shasum -a 256 -c SHA256SUMS >/dev/null)
out=$(mktemp -d "$PWD/$d/replay.XXXXXXXX")
echo "Fresh output: $out"
export LEAN_PATH="$out" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python3 -B "$d/route.py" "$out/src"
for m in "${modules[@]}"; do
  src="$d"
  [[ $m != Route6 ]] || src="$out/src"
  echo "== $m"
  "$@" lake env lean -j 1 -DwarningAsError=true -R "$src" -o "$out/$m.olean" "$src/$m.lean" |
    tee "$out/$m.log"
done
awk '/depends on axioms:/{p=1}p{print} /\]$/{p=0}' "$out"/{Balanced,Triple,Four,Finish}.log >"$out/axioms.txt"
for t in Balanced.{balanced,prescribed,three_contacts} Settle4.{four_anchors,four_rule,five_uniform,large_reduction}; do
  rg -Fq "'$t' depends on axioms:" "$out/axioms.txt"
done
awk '/depends on axioms:/{p=$1} /native_decide/{n[p]++} /sorryAx/{bad=1}
  END{exit bad || n["\047Settle4.four_anchors\047"] != 103 ||
        n["\047Settle4.five_uniform\047"] != 119 || n["\047Settle4.large_reduction\047"] != 119}' "$out/axioms.txt"
echo "Verified ${#modules[@]} modules. Axioms: $out/axioms.txt"
