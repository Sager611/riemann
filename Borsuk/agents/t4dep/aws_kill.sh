#!/bin/bash
# aws_kill.sh (agent t4dep): kill this agent's AWS processes whose command line matches PATTERN.  Usage: bash Borsuk/agents/t4dep/aws_kill.sh PATTERN
PAT=$1
cd /Users/adriansager/playground/riemann
bash Borsuk/.scratch/aws_sg_fix.sh >/dev/null
IP=$(aws ec2 describe-instances --filters Name=tag:Project,Values=borsuk-n8 Name=instance-state-name,Values=running --query 'Reservations[0].Instances[0].PublicIpAddress' --output text)
K="ssh -i $HOME/.ssh/borsuk-key.pem -o ConnectTimeout=90 -o StrictHostKeyChecking=accept-new"
$K ec2-user@$IP "pkill -f 'agents/t4dep/.*$PAT' ; sleep 1; ps -eo args | grep 'agents/t4dep' | grep -v grep | wc -l"
