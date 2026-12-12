"""Rational bounds for two jointly moved side-3 points on fixture E."""
# ruff: noqa: INP001, T201

import sys
from fractions import Fraction as Q
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "xmid4"))

import polar_check as p
from bridge_check import V, check_bridge, score_row
from check import Site, Vec, active_rule, canonical, dot, need, sub
from interval_check import pow_scores, sqdist

S = p.T**2
R0, R = p.R0, p.R1
RAD = Q(59, 100)
SCALE = Q(587, 1000), Q(589, 1000)
LAM, MU, NU, TAU = Q(5, 8), Q(29, 25), Q(7, 16), Q(57, 100)
D2 = Q(27, 100)


def _far(d2: Q) -> bool:
    return d2 > S


def _bound_residuals(frame: tuple[Vec, ...], sites: tuple[Site, ...], tau: Q) -> None:
    _, b, c, d, _ = p.payload()
    delta1, delta2 = sub(sites[3], sites[1]), sub(sites[3], sites[2])
    for rho in SCALE:
        g1, g2 = (score_row(delta, frame, rho) for delta in (delta1, delta2))
        e2 = tuple(rho*h - (u+v)/2 for h, u, v in zip(frame[2], g1, g2, strict=True))
        need(dot(e2, e2) < Q(1, 100), "side-3 contact residual")
        e = tuple(z - LAM*u - MU*v + NU*g + tau*rho*h
                  for z, u, v, g, h in zip(d, b, c, g1, frame[3], strict=True))
        need(dot(e, e) < Q(1, 200)**2, "shared-guard residual")


def _check() -> None:
    check_bridge()  # fixed-tip negative control, with its distinct <39/50 certificate
    need(not _far(S) and _far((1+S)/2), "strict threshold")
    payload = p.payload()
    a, b, c, d, beacon = payload
    raw = tuple((*p.sphere(p.row(chart)), Q(0)) for chart in p.CHARTS)
    frame, defects = canonical(raw, 3*R)
    key, sites = active_rule(defects)
    need(frame == raw and key == "c26", "fixture frame")
    lo, hi = SCALE
    need(lo > 0 and lo**2 < R0 <= R < hi**2 < RAD**2, "scale bracket")
    labels = (1, 4, 4, 1, 4, 1, 2, 3, 4)
    for rho in SCALE:
        heads = tuple(tuple(rho*t for t in h) for h in frame)
        for x, i in zip((*payload, *heads), labels, strict=True):
            scores = pow_scores(frame, sites, rho, x)
            need(all(scores[i] > s for j, s in enumerate(scores[1:], 1) if j != i),
                 "strict side")
    need(all(not _far(sqdist(V, x)) for x in (a, b, c, beacon)) and _far(sqdist(V, d)),
         "fixed-tip cap {C,D}")
    need(min(LAM, MU, NU, TAU) > 0, "positive multipliers")
    _bound_residuals(frame, sites, TAU)
    rejected = False
    try:
        _bound_residuals(frame, sites, Q(0))
    except ValueError as exc:
        rejected = str(exc) == "shared-guard residual"
    need(rejected, "guard residual must fail without contact term")

    bias1, bias2 = (sites[3][4] - sites[j][4] for j in (1, 2))
    need(2*R + bias1 + bias2 + 2*RAD/10 < S, "no XOR with the side-3 contact")
    need(dot(d, d) < D2 and D2 + 2*R < S, "no far triangle at D")

    # §G on B,C. Its cap and diameter apply to w and to the original guard A.
    k, m2 = S/2-R, R-S/4
    need(min(k, m2) > 0, "positive cap constants")
    alpha = k*k/m2
    need(0 < alpha < R and 4*(R-alpha) < Q(2, 5) < S, "common-neighbour diameter")
    need(Q(16, 25)**2 > Q(2, 5), "common-neighbour norm bracket")
    upper = -(LAM+MU)*k + NU*bias1 + TAU*(1-R0-alpha)/2 + (RAD+Q(16, 25))/200
    need(upper < -Q(3, 20), "BC guard cannot be near the D-far lens")
    gap = S - (D2+3*R)/2
    need(gap > 0 and gap*gap > R*(D2+R-Q(7, 25)), "connector needs D·w > -7/50")
    print(f"full band: shared guard D·w < {float(upper):.7f}; one pair cannot return")
    print("strict equality, fixed tip, and missing-contact mutation checked")


if __name__ == "__main__":
    _check()
