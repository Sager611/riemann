#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
shasum -a 256 -c SHA256SUMS
deno lint --no-config check.ts
deno check --no-config --cached-only check.ts
deno run --no-config --cached-only check.ts
bad() {
  local got rc=0
  got=$(deno run --no-config --cached-only check.ts "$1" 2>&1) || rc=$?
  if [[ "$rc" != 1 || "$got" != *"Error: $2"* ]]; then
    printf 'Unexpected result for %s (exit %s):\n%s\n' "$1" "$rc" "$got" >&2
    return 1
  fi
  printf '%s: rejected at %s\n' "$1" "$2"
}
bad strict 'cutoff equality is forbidden, not antipodal'
bad antipode 'cutoff equality is forbidden, not antipodal'
bad activation 'true interior-radius unit activation'
bad frozen 'adaptive high assignment must extend'
bad widen 'h cap inequality'
