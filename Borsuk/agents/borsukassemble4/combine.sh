#!/usr/bin/env bash
set -euo pipefail
dir=Borsuk/agents
shasum -a 256 -c "$dir/borsukassemble4/UPSTREAM.sha256" >&2
sources=("$dir/borsukbranch/Guarded.lean" "$dir/borsukextend4/Extension.lean"
  "$dir/borsuknull4/NullImage.lean" "$dir/borsukassemble4/Assembly.lean"
  "$dir/borsukassemble4/Transport.lean" "$dir/borsukassemble4/Control.lean")
awk '/^import /' "$@" "${sources[@]}" | LC_ALL=C sort -u
for source in "${sources[@]}" "$@"; do
  printf '\n'
  awk '!/^import /' "$source"
done
