#!/bin/bash
cd "$(dirname "$0")"
for spec in "sigma_0.6 0.0" "sigma_0.6 0.01" "sigma_1.0 0.0" "lenz_0.6_0.5 0.0" "lenz_0.6_0.5 0.01" "lenz_0.6_0.25 0.0" "lenz_1.0_0.5 0.0" "hub_1.0 0.0" "hub_1.0 0.01"; do
  set -- $spec
  uv run --no-project --with numpy --with scipy python local_capture2.py 0.3101 $1 $2 600
done

