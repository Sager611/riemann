#!/bin/bash
# simplex8: reproduce every certified computation (run from the repo root). Plain python3, no packages except
# cert_local8.py (numpy + scipy for the LP that proposes the weights; the weights are then checked in exact arithmetic).
set -eo pipefail
cd "$(dirname "$0")/../../.."
for n in 3 4 5 6 7; do python3 Borsuk/agents/simplex8/cert_phi.py $n 0 44; done
python3 Borsuk/agents/simplex8/cert_phi.py 8 32 44
UV_OFFLINE="${UV_OFFLINE:-1}" uv run --no-project --with numpy --with scipy python Borsuk/agents/simplex8/cert_local8.py | tail -1
python3 Borsuk/agents/simplex8/cert_sharp8.py
