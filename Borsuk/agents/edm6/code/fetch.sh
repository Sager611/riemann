#!/bin/bash
# edm6 fetch: like Borsuk/.scratch/aws_fetch.sh but excludes bulky solver artifacts (*.cnf, *.drat, *.lrat, *.npz).
cd /Users/adriansager/playground/riemann
bash Borsuk/.scratch/aws_sg_fix.sh >/dev/null
IP=$(aws ec2 describe-instances --filters Name=tag:Project,Values=borsuk-n8 Name=instance-state-name,Values=running --query 'Reservations[0].Instances[0].PublicIpAddress' --output text)
K="ssh -i $HOME/.ssh/borsuk-key.pem -o ConnectTimeout=90 -o StrictHostKeyChecking=accept-new"
rsync -az -e "$K" --exclude '*.cnf' --exclude '*.drat' --exclude '*.lrat' --exclude '*.npz' ec2-user@$IP:riemann/Borsuk/agents/edm6/aws/ Borsuk/agents/edm6/aws/
$K ec2-user@$IP "ps -eo etimes,args | awk '/agents\/edm6\/aws/ && !/awk/' | cut -c1-160; uptime"
