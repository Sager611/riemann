#!/bin/bash
# Rebuild all lean58 modules in dependency order (repo root). Usage: bash Borsuk/agents/lean58/rebuild_all.sh
cd "$(dirname "$0")/../../.."
for m in LNBasic LNRows LNCone LNMain LNThmA LNPhiChk LNPhiCert LNThmB LNB8Phi LNB8A LNBary LNB8G1 LNB8G2 LNB8G3 LNLowOdd LNLowSharp $EXTRA; do
  bash Borsuk/agents/lean58/build.sh $m || { echo "FAILED $m"; exit 1; }
done
echo "ALL OK $(date -u +%FT%TZ)"

