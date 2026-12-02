#!/bin/bash
# ps_dr5.sh: snapshot of agent dr5 processes (cpu time, rss) into aws/ps.txt
ps -eo pid,etimes,times,rss,args | awk '/agents\/dr5\/(slice_run|tree_check|cover_check|coverbb)/ && !/awk/ && !/bash -c/' | cut -c1-200 > Borsuk/agents/dr5/aws/ps.txt
uptime >> Borsuk/agents/dr5/aws/ps.txt
