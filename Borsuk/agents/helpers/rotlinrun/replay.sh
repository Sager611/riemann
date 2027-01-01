#!/bin/sh
set -eu
cd "$(dirname "$0")"
export LC_ALL=C OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MallocLargeCache=0
export PYTHONDONTWRITEBYTECODE=1
mode=${1:-weak}
[ "$#" -le 1 ] || exit 2
case "$mode" in
    weak) h=17/250 ;;
    sharp) h=78/625 ;;
    *) echo 'usage: replay.sh [weak|sharp]' >&2; exit 2 ;;
esac
py=${PYTHON:-python3}
dir=$(mktemp -d "$PWD/.replay.XXXXXXXX")
trap 'rm -rf -- "$dir"' EXIT
trap 'exit 130' INT
trap 'exit 143' TERM
export TMPDIR="$dir"
xi=1/100000
printf 'params %s %s\n' "$xi" "$h" > "$dir/run.log"
cp generate.py "$dir/"
"$py" -I -B "$dir/generate.py" "$xi" "$h" 1
"$py" -I -B verify_manifest.py "$mode" "$dir" >> "$dir/run.log"
"${CXX:-c++}" -std=c++20 -O3 -fno-fast-math -ffp-contract=off -frounding-math \
    -Wall -Wextra -Werror integral.cpp -o "$dir/integral"
(
    cd "$dir"
    run() {
        rc=0
        ./integral "$1" "$2" 1 "$2" || rc=$?
        [ "$rc" -le 1 ]
    }
    run 0 19
    run -1 19
    if [ "$mode" = weak ]; then run 9 21; fi
) >> "$dir/run.log"
cat "$dir/run.log"
"$py" -I -B check.py "$dir/run.log"
