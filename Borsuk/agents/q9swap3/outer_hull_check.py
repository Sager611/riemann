"""Rational constants for same-cutoff domination by an enlarged guard hull."""

from fractions import Fraction as Q
from sys import argv

from chain_check import GAP, SITE_SEP, B, C, H, require

RHO = Q(1, 10**9)
SHELL = Q(999, 1000)
SEPARATION = Q(1, 6)


def main() -> None:
    """Check the layer and gate derivative cuts and the clustered variance margin."""
    require(argv[1:] in ([], ["--mutate"]), "unknown arguments")
    eta = Q(1, 100) if argv[1:] else Q(1, 10000)
    eps = 3 * RHO
    require(GAP - 2 * eps > SHELL and SITE_SEP - 4 * eps > SEPARATION, "shell or separation margin")
    delta = 1 - GAP
    require((1 - 12 * delta) * SEPARATION > delta and 2 * (eps + 12 * delta) < C,
            "cluster localization or label gap")
    require(0 < H.lo <= H.hi and 0 < B < 1, "bad inherited heights")
    layer_k = SHELL - Q(15, 16) - H.hi**2 + 2 * H.lo / 3
    moment = (Q(16, 25)**2 + Q(41, 25)**2) / 8
    require(layer_k > Q(4, 25) and moment > Q(1, 2) - Q(4, 25), "layer moment cut failed")
    layer_d = 1 - SHELL - Q(7, 16) - H.lo**2 + 2 * (Q(1, 3) - H.lo)
    require(layer_d + 2 * eta + 9 * RHO < 0, "layer domination derivative failed")
    gate_k = Q(3, 16) + C**2 / 2 - C / 4
    gate_mass = (SHELL - Q(1, 2) - gate_k - 2 * B * (1 - B)) / (Q(1, 2) + C)
    require(gate_mass > -Q(1, 5), "gate mass cut failed")
    gate_d = Q(1, 4) - 3 * C / 2 + Q(1, 5) + Q(3, 200) + Q(1, 50)
    require(gate_d + 2 * eta + 9 * RHO < 0, "gate domination derivative failed")
    require(eta < Q(1, 100) and B - 1 + eta * (1 + 6 * (H.hi + B)) < 0, "outward separation failed")
    print("Universal parent transfer: layer/gate sectors and convex hull, squared cap >= 9999/10000")


if __name__ == "__main__":
    main()
