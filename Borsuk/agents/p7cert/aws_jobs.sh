#!/bin/bash
# AWS: run the shell lines of JOBFILE in parallel (each line has its own redirections).  usage: bash Borsuk/agents/p7cert/aws_jobs.sh JOBFILE NPROC
xargs -P $2 -d '\n' -I{} sh -c '{}' < $1
echo done
