#!/usr/bin/env bash
# Place replay.sh and ratio.sh beside SHA256SUMS and its listed source paths.
# Replays the integral certificates, not the geometric reductions.
# Requires Clang (C++20 strict FP), Python 3.10+, and standard shell utilities.
# Node is needed only for ratio, patch only for halo. No prebuilt outputs.
set -euo pipefail
bundle=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
(($#)) || set -- main
for mode; do case "$mode" in main|ratio|halo|defect|free) ;; *)
  printf 'Usage: %s [main|ratio|halo|defect|free]...\n' "$0" >&2; exit 2 ;;
esac; done
work=$(mktemp -d "${TMPDIR:-/tmp}/rotation.XXXXXXXX")
trap 'rm -rf -- "$work"' EXIT
trap 'exit 130' INT
trap 'exit 143' TERM
work=$(cd -- "$work" && pwd)
cd "$work"
export LC_ALL=C TMPDIR="$work" CLANG_MODULE_CACHE_PATH="$work/modules"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
ulimit -c 0
sha() { if command -v sha256sum >/dev/null; then sha256sum "$@"; else shasum -a 256 "$@"; fi; }
pin() { local actual; actual=$(sha "$2"); [[ ${actual%% *} == "$1" ]] || { echo "Hash mismatch: $2" >&2; exit 1; }; }
while read -r hash file; do
  [[ $hash =~ ^[0-9a-f]{64}$ && $file =~ ^[a-z][a-z0-9]*/[a-zA-Z0-9_.-]+$ && $file != */. && $file != */.. ]]
  mkdir -p -- "${file%/*}"
  cp -- "$bundle/$file" "$file"
done < "$bundle/SHA256SUMS"
sha -c "$bundle/SHA256SUMS" >/dev/null
py() { python3 -IB "$@"; }
build() { "${CXX:-clang++}" -std=c++20 -O2 -Wall -Wextra -Wpedantic -Werror -fno-modules \
  -ffp-model=strict -ffp-contract=off "$@"; }
strips() {
  py rotstrips/generate.py
  pin f1297e00b0ac6d6cb7e39cd84b7793c3923b25e34c302eaf47b01aab5ef169b3 rotstrips/tiles.hpp
  py rotstrips/audit.py
  py rotvalidate/check.py rotstrips
}
negative() { awk -v n="$1" '$1=="fixed" {
  if (NF!=6 || $2!=++i || $3!=16 || $4!=65536 || $5 !~ /^-[1-9][0-9]*$/ ||
      $6 !~ /^[0-9a-f]+$/ || length($6)!=16) exit 2; print
} END {if(i!=n) exit 2}' "$2"; }
coarse() {
  local rc=0
  "./$1" "$2" 0 1 0 > coarse.out || rc=$?
  [[ $rc == 1 ]]
  awk -v t="$2" '$1=="fixed" && $2==t && $3==0 && $4==1 && $5~/^[0-9]+$/ {++ok} END {exit (ok!=1)}' coarse.out
}
main() {
  strips
  build rotstrips/smoke.cpp -o strip-test
  ./strip-test
  build rotfix/gram_audit.cpp -o gram
  build rotfix/integral.cpp -o high
  ./gram 16 > high.rows
  ./high 0 16 65536 16 > high.out
  negative 8 high.out >> high.rows
  awk '$1=="gram" || $1=="fixed"' rotfix/numerators.txt > high.expected
  diff -u high.expected high.rows
  coarse high 1
  py rotlow/generate.py 32
  pin 25962227b1ba6e5d0fa6bc6392b8cd5bfd2f4a7c8ad8b9244b5735fe7b60757c rotlow/32/tiles.hpp
  py rotlow/audit.py 32
  build -I rotlow/32 rotlow/integral.cpp -o low
  ./low check
  ./low 0 16 65536 16 > low.out
  negative 32 low.out > low.rows
  pin 0257df4167c5d31750b8fc424795aa7099d8954e22b984ce8b0c40050b063245 low.rows
  ./low 32 16 65536 16 > mask.out
  awk '$1=="fixed"' mask.out > mask.rows
  tail -n 1 low.rows | diff -u - mask.rows
  coarse low 32
  printf 'Certified: high 8/8 and low 32/32 strictly negative; exact rows, Gram audit and negative controls passed.\n'
}
band() (
  cd "$1"; shift
  build integral.cpp -o integral
  py generate.py "$1" "$2"
  ./integral 0 "$3" "$((1<<$3))" "$3" > sums.out
  py check.py sums.out "$3" "$1" "$2"
)
for mode; do
  case "$mode" in
    main) main ;;
    ratio) strips; source "$bundle/ratio.sh"; ratio ;;
    halo)
      patch -s -f -o rothalo/generate.py rotwide/generate.py rothalo/generate.patch
      patch -s -f -o rothalo/integral.cpp rotwide/integral.cpp rothalo/integral.patch
      band rothalo 1/10000 1/900 18 ;;
    defect) band rotdefect 3/25000 3/5000 18 ;;
    free) band rotfree 1/10000 1/2000 19 ;;
  esac
done
