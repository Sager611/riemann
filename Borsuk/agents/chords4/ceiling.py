"""Ceiling of the decoupled (layer x cap) method (agent chords4; LAYER.md §9). Rigorous eps(delta), rho1(delta) from layer_bound.bnb;
then the decoupled value for a body whose zero-set area is A (A = 16.9: star-type body near r = 0.306; A = 4 pi: one great sphere),
V(A) = 15 g(rho1/s0) * 2 eps A / (s0 * 2 pi^2)   (the method's bound with the exact area and gradient s0; HEURISTIC use).
Usage: uv run --no-project --with mpmath python ceiling.py
"""
from __future__ import annotations

import math

from iv import I
from layer_bound import bnb

S0 = math.sqrt(1 / 20)
for num in (6, 7, 8, 9, 10, 12):
    delta = I.exact(num, 1000)
    eps, _ = bnb(delta, "eps", "max")
    rho1, _ = bnb(delta, "rho1", "max")
    x = rho1 / S0
    g = (1 - math.sqrt(1 - x * x)) / 2 if x < 1 else 0.5
    vals = [15 * g * 2 * eps * A / (S0 * 2 * math.pi ** 2) for A in (16.9, 4 * math.pi)]
    print(f"delta={num / 1000:.3f}  eps={eps:.5f} ({eps / (num / 1000):.2f} delta)  rho1={rho1:.5f}  cap g={g:.4f}  "
          f"V(16.9)={vals[0]:.3f}  V(4pi)={vals[1]:.3f}", flush=True)
