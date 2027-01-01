#!/usr/bin/env bash
# Usage: ./smoke.sh SOURCE_ROOT [main|ratio|halo|defect|free]...
# SOURCE_ROOT supplies only the paths named in SHA256SUMS.
set -euo pipefail
bundle=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
src=$(cd -- "${1:?Supply the root containing the manifest sources}" && pwd)
shift
out=$(mktemp -d "${TMPDIR:-/tmp}/rotation-export.XXXXXXXX")
trap 'rm -rf -- "$out"' EXIT
trap 'exit 130' INT
trap 'exit 143' TERM
out=$(cd -- "$out" && pwd)
mkdir -p "$out/clean export" "$out/tmp"
cd "$out/clean export"
cp -- "$bundle/"{replay.sh,ratio.sh,SHA256SUMS} .
chmod +x replay.sh
while read -r hash file; do
  [[ $hash =~ ^[0-9a-f]{64}$ && $file =~ ^[a-z][a-z0-9]*/[a-zA-Z0-9_.-]+$ && $file != */. && $file != */.. ]]
  mkdir -p -- "${file%/*}"
  cp -- "$src/$file" "$file"
done < SHA256SUMS
env -i PATH="$PATH" HOME="$out" TMPDIR="$out/tmp" CXX="${CXX:-clang++}" ./replay.sh "$@"
