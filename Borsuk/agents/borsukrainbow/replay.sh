#!/usr/bin/env bash
set -euo pipefail
dir=Borsuk/agents/borsukrainbow
shasum -a 256 -c "$dir/SHA256SUMS"
deno check --no-config "$dir/check.ts"
deno lint --no-config "$dir/check.ts"
deno run --no-config "$dir/check.ts"
test_mutation() {
  local mode="$1" expected="$2" output
  if output=$(deno run --no-config "$dir/check.ts" "$mode" 2>&1); then
    printf 'Mutation passed: %s\n' "$mode" >&2
    return 1
  fi
  if [[ "$output" != *"$expected"* ]]; then
    printf 'Wrong failure for %s:\n%s\n' "$mode" "$output" >&2
    return 1
  fi
  printf 'Rejected %s: %s\n' "$mode" "$expected"
}
test_mutation weak 'unpacked demand loses the eighth tag'
test_mutation naked-pack 'unpacked demand loses the eighth tag'
test_mutation drop-active 'all four unit activations'
test_mutation centres-only 'high product crosses cutoff although centres pass'
test_mutation lift-vertices 'lift maximum need not be a vertex'
test_mutation drop-polar-buffer 'finite polar need not equal actual clipped polar'
test_mutation merge-apices 'joined apices spend two different tags'
