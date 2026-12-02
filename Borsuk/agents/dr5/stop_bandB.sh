#!/bin/bash
# stop_bandB.sh: orchestrator review 2013 — stop band B (queue qB2 and its processes); band-A cross-check (qT, tree_check.py) keeps running (agent dr5)
for i in 1 2; do pkill -f 'agents/dr5/qB2.txt'; pkill -f 'agents/dr5/out/aggB2_'; sleep 2; done
