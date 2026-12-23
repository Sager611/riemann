#!/usr/bin/env bash
set -euo pipefail
p=Borsuk/agents/borsukborrow
py=${PYTHON:-python3}
"$py" -B -O "$p/hold_check.py"
"$py" -B -O "$p/obstruction.py"
control() {
    local out
    if out=$("$py" -B -O -u "$p/hold_check.py" "$1" 2>&1); then
        printf 'accepted negative control: %s\n' "$1" >&2
        return 1
    fi
    [[ "${out##*$'\n'}" == "$2" ]]
    printf '%s: %s\n' "$1" "$2"
}
control drop-port 'support signature'
control old-collision 'old-port only'
control new-collision 'new-port only'
