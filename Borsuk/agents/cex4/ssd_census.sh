#!/bin/bash
# census of Theorem E on the 490 numerical ssd sets in R^4 (agent cex4); run on remote from [local path]
cd $(git rev-parse --show-toplevel)
ls Borsuk/agents/cex4/ssd4/*.npy > Borsuk/agents/cex4/aws/ssd_list.txt
split -n l/10 -d Borsuk/agents/cex4/aws/ssd_list.txt Borsuk/agents/cex4/aws/ssd_chunk_
for f in Borsuk/agents/cex4/aws/ssd_chunk_*; do
  ( while read g; do timeout 900 $PY Borsuk/agents/cex4/thmE_test.py $g 60 1 1e-6 >> $f.thmE.jsonl 2>/dev/null; done < $f ) &
done
( timeout 30000 $PY Borsuk/agents/cex4/sph_tight.py Borsuk/agents/cex4/aws/ssd_tight.jsonl $(cat Borsuk/agents/cex4/aws/ssd_list.txt) > /dev/null 2>&1 ) &
wait
