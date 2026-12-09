"""Exact opposite-side bridge onto E, with no possible return via the new tip."""

from fractions import Fraction as Q

import polar_check as p
from check import Vec, active_rule, canonical, dot, need, sub
from interval_check import pow_scores, sqdist, sqrt_bracket

V = tuple(Q(a, 10**7) for a in (-377073, 5470956, 27343, -924575))
MATE_SQ = Q(39, 50)


def score_row(delta: Vec, frame: tuple[Vec, ...], rho: Q) -> Vec:
    edges = tuple(sub(h, frame[0]) for h in frame[1:])
    return (*(-rho * dot(delta[:3], (e[j] for e in edges)) for j in range(3)), delta[3])


def check_bridge() -> None:
    p.check_blocker()
    raw = tuple((*p.sphere(p.row(v)), Q(0)) for v in p.CHARTS)
    frame, defects = canonical(raw, 3*p.R1)
    key, sites = active_rule(defects)
    need(key == 'c26', 'unchanged frame')
    a, b, c, d, beacon = p.payload()
    need(dot(V, V) < p.R0 and -Q(1, 2) < V[3] < 0, 'interior opposite tip')
    need(d[3] > 0 and p.T*p.T < sqdist(d, V) <= 1, 'exact far bridge')
    need(all(sqdist(V, w) < p.T*p.T for w in (a, b, c, beacon)), 'unique new far edge')
    bracket = sqrt_bracket(3*p.R0)[0], sqrt_bracket(3*p.R1)[1]
    deltas = sub(sites[3], sites[1]), sub(sites[3], sites[2])
    alpha, beta = Q(12, 25), Q(41, 100)
    bias = alpha*deltas[0][4] + beta*deltas[1][4]
    residuals: list[Q] = []
    for rho in bracket:
        heads = tuple(tuple(rho * t for t in h) for h in frame)
        need(all(sqdist(V, w) < p.T*p.T for w in heads), 'contact compatibility')
        scores = pow_scores(frame, sites, rho, V)
        need(min(scores[3] - scores[j] for j in (1, 2, 4)) > Q(9, 100), 'site 3 strict')
        g, h = (score_row(row, frame, rho) for row in deltas)
        r = tuple(v - alpha*u - beta*w for v, u, w in zip(V, g, h, strict=True))
        residuals.append(dot(r, r))
    gap = MATE_SQ - (p.R1 + dot(V, V) + 2*bias)
    need(gap > 0 and 4*bracket[1]**2 * max(residuals) < gap*gap, 'no site-3 far mate')
    print(f'DV squared = {float(sqdist(d, V)):.8f}; any site-3 mate has d² < {MATE_SQ}')


if __name__ == '__main__':
    check_bridge()
