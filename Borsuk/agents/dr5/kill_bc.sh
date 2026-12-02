#!/bin/bash
# kill_bc.sh: stop the band-B/C tasks of the running queue (agent dr5); band-A tasks keep running
for i in 1 2; do pkill -f 'agents/dr5/out/aggB_'; pkill -f 'agents/dr5/out/boxes_w7_C'; sleep 2; done
