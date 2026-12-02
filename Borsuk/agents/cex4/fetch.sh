#!/bin/bash
# cex4 fetch: like Borsuk/.scratch/aws_fetch.sh but never pulls large SAT files (*.cnf, *.drat, *.lrat).
cd /Users/adriansager/playground/riemann
bash Borsuk/.scratch/aws_sg_fix.sh >/dev/null
IP=$(aws ec2 describe-instances --filters Name=tag:Project,Values=borsuk-n8 Name=instance-state-name,Values=running --query 'Reservations[0].Instances[0].PublicIpAddress' --output text)
K="ssh -i $HOME/.ssh/borsuk-key.pem -o ConnectTimeout=90 -o StrictHostKeyChecking=accept-new"
mkdir -p Borsuk/agents/cex4/aws
rsync -az --exclude '*.cnf' --exclude '*.drat' --exclude '*.lrat' -e "$K" ec2-user@$IP:riemann/Borsuk/agents/cex4/aws/ Borsuk/agents/cex4/aws/
$K ec2-user@$IP "ps -eo etimes,args | awk '/agents\/cex4\/aws/ && !/awk/' | cut -c1-160; ls -la riemann/Borsuk/agents/cex4/aws/*.drat riemann/Borsuk/agents/cex4/aws/*.cnf 2>/dev/null; uptime"
