#!/bin/bash
set -eu
d=Borsuk/agents/helpers/arcqchain
deadline=$1
while :; do
  cpu=$(top -l 2 -s 1 -n 0 | awk '/CPU usage/ {idle=$7} END {print 100-idle}')
  ram=$(vm_stat | awk -v bytes="$(sysctl -n hw.memsize)" '
    NR==1 {size=$8}
    /Pages wired down:|Pages occupied by compressor:|Anonymous pages:/ {sum+=$NF}
    END {if (size<=0 || sum<=0 || bytes<=0) exit 1; printf "%.4f", 100*sum*size/bytes}')
  printf '%s CPU=%s%% RAM=%s%%\n' "$(date -u '+%F %T')" "$cpu" "$ram" >> "$d/preflight.log"
  if awk -v c="$cpu" -v r="$ram" 'BEGIN {exit !(c<80 && r<80)}'; then exit 0; fi
  left=$(( deadline - $(date +%s) ))
  if (( left <= 0 )); then exit 1; fi
  delay=$(( 60 + RANDOM % 241 ))
  if (( delay > left )); then delay=$left; fi
  sleep "$delay"
done
