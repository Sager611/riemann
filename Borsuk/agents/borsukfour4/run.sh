#!/bin/bash
# Run detached from this directory. The caller must not run a second copy.
set -eu
cd "$(dirname "$0")"
d=work/r2
mkdir -p "$d"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
complete=no
trap 'if [[ $complete == no ]]; then echo "FAILED: inspect build.log, replay_*.log and collect.log" >"$d/VERDICT"; fi' EXIT
echo RUNNING >"$d/VERDICT"
if [[ ${1:-} != --resume ]]; then python3 replay.py build >"$d/build.log" 2>&1; fi
inc=$((15-$(python3 -c 'import os;print(os.getpriority(os.PRIO_PROCESS,0))')))
for k in 0 1; do
    nice -n "$inc" python3 -u replay.py all "$k" 2 >>"$d/replay_$k.log" 2>&1 &
    pid[$k]=$!
    echo "$!" >"$d/replay_$k.pid"
done
rc=0
for k in 0 1; do wait "${pid[$k]}" || rc=1; done
((rc==0)) || exit 1
python3 collect.py >"$d/cert.tmp" 2>"$d/collect.log"
mv "$d/cert.tmp" "$d/cert.log"
{ echo 'PASS 1233/1233: verified checker/input hashes, endpoints, exits and retained raw/packed SHA-256'; shasum -a 256 "$d/cert.log" "$d/build.sha256"; head -2 "$d/build.sha256"; } >"$d/VERDICT.tmp"
mv "$d/VERDICT.tmp" "$d/VERDICT"
complete=yes
