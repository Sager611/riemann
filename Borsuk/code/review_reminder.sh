#!/bin/bash
# Every 4 h (wall clock; robust to timer coalescing): message the Borsuk agent's pi session (Orca terminal) to rerun the
# methodology review (Adrian, 2026-12-01).
T=${1:-term_34ef6fcb-3009-41a7-84f9-7713b268b418}
O=/Applications/Orca.app/Contents/Resources/bin/orca
next=$(( $(date +%s) + 14400 ))
while true; do
  sleep 60
  if [ "$(date +%s)" -ge "$next" ]; then
    $O terminal send --terminal "$T" --text "4-hourly methodology review (Adrian): run uv run --no-project python Borsuk/code/review_digest.py, then the pi reviewer subagent with Borsuk/reviews/PROMPT.md + Borsuk/.scratch/review_digest.md inline; save to Borsuk/reviews/<UTC>.md; act on the feedback (STOP/START/CHANGE) and log it in STATUS." --json > /dev/null
    sleep 3
    $O terminal send --terminal "$T" --enter --json > /dev/null
    date -u '+sent %Y-%m-%d %H:%M'
    next=$(( next + 14400 ))
  fi
done
