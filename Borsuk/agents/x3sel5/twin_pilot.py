"""Targeted numerical lift pilot: hard phases with one co-bearing fourth point."""

# /// script
# dependencies = ["numpy", "scipy", "python-sat"]
# ///
from argparse import ArgumentParser
from itertools import combinations, permutations, product
from math import acos, asin, cos, pi, radians, sqrt
from sys import stdout

import numpy as np
from numpy.typing import NDArray
from pysat.solvers import Glucose4
from scipy.optimize import minimize

type E = tuple[int, int]
type Vec = NDArray[np.float64]
N = 10
OWN = (0, 0, 0, 1, 1, 1, 2, 2, 2, 0)
OWNV = np.array(OWN)
T2 = 0.998001
A, C = 0.3042, 226000 / 679999
EDGES = tuple((i, j) for i, j in combinations(range(N), 2) if OWN[i] != OWN[j])
EID = {e: k for k, e in enumerate(EDGES, 1)}
PAIR = {e: OWN[e[0]] + OWN[e[1]] - 1 for e in EDGES}
PREV = {e: (OWN[e[1]] - OWN[e[0]]) % 3 == 1 for e in EDGES}
def menus(aa: tuple[float, ...]) -> tuple[tuple[int, ...], ...]:
    rows = {
        tuple(p[int((x-s) % 360 // 120)] for x in aa)
        for s in aa for p in permutations((0, 3, 4))
    }
    return tuple(a[:3] + b + c + a[3:] for a, b, c in product(
        sorted(a for a in rows if 3 in a and 4 in a and a.index(3) < a.index(4)),
        permutations((1, 3, 4)), permutations((2, 3, 4)),
    ))
LEFT, RIGHT = np.triu_indices(N + 3, 1)
TRIS = tuple(tuple(EID[e] for e in combinations(tri, 2)) for tri in combinations(range(N), 3)
             if len({OWN[v] for v in tri}) == 3)


def bearing(d: float, e: float, aa: tuple[float, ...]) -> tuple[float, ...]:
    return (*aa[:3], d, 120 + d, 240 + d, e, 120 + e, 240 + e, aa[3])


def angle(x: float, y: float) -> float:
    return abs((x - y + 180) % 360 - 180)


def cap(r: float, angle_deg: float) -> float:
    m = acos(1 - 1 / (2 * r))
    if angle_deg > 90:
        return m
    c = r - 1 / 16
    q = (T2 - 2 * r + cos(radians(angle_deg)) / 8) / (2 * c)
    if q > 1:
        return 0.
    return min(m, 2 * asin((1 - 2 * r) / (2 * sqrt(r * c))) + acos(q))


def candidates(d: float, e: float, aa: tuple[float, ...]) -> tuple[tuple[E, ...], ...]:
    ts = bearing(d, e, aa)
    ms = menus(aa)
    angles = {f: angle(ts[f[0]], ts[f[1]]) for f in EDGES}
    rad = (0.3043, 0.307, 0.311, 0.316, 0.321, 0.326, 0.329, 0.332, C)
    rcap = {f: tuple(cap(r, v) for r in rad) for f, v in angles.items()}
    clauses: list[list[int]] = [
        [k for (i, j), k in EID.items() if m[i] == m[j]] for m in ms
    ]
    clauses.extend([-x for x in t] for t in TRIS)
    for f, k in EID.items():
        v = angles[f]
        if max(c + 2*cap(r, 180) for c, r in zip(rcap[f], rad, strict=True)) < 2*pi - 0.004:
            clauses.append([-k])
        if v <= 97:
            p, q = (len(EDGES) + 1 + i for i in f)
            clauses.extend(([-k, p if PREV[f] else -p], [-k, -q if PREV[f] else q]))
    near = tuple(f for f, v in angles.items() if v <= 60)
    for f, g in combinations(EDGES, 2):
        u, v = angles[f], angles[g]
        k, l = EID[f], EID[g]
        same = PAIR[f] == PAIR[g]
        if u <= 60 and v <= 60 and (not same or (
            angle(ts[f[0]], ts[g[0]]) >= 120 and angle(ts[f[1]], ts[g[1]]) >= 120
        )):
            clauses.append([-k, -l])
        if not same and max(x + y + cap(r, 180) for x, y, r in zip(rcap[f], rcap[g], rad, strict=True)) < 2*pi - 0.004:
            clauses.append([-k, -l])
        if same and f[0] != g[0] and f[1] != g[1]:
            w = max(angle(ts[f[0]], ts[g[1]]), angle(ts[f[1]], ts[g[0]]))
            if min(u, v) <= 60 and max(u, v) <= 90 and w >= 150:
                clauses.append([-k, -l])
            if max(u, v) <= 75 and w >= 165:
                clauses.extend([-k, -l, -EID[h]] for h in near)
    out: list[tuple[E, ...]] = []
    with Glucose4(bootstrap_with=clauses) as s:
        while len(out) < 2 and s.solve():
            model = s.get_model()
            if model is None:
                raise ValueError("missing model")
            keep = {f for f, ident in EID.items() if model[ident-1] == ident}
            for f in sorted(keep):
                if all(any(m[i] == m[j] for i, j in keep - {f}) for m in ms):
                    keep.remove(f)
            rows = tuple(sorted(keep))
            s.add_clause([-EID[f] for f in rows])
            out.append(rows)
    return tuple(out)


def fit(d: float, e: float, aa: tuple[float, ...], edges: tuple[E, ...], rng: np.random.Generator) -> tuple[float, Vec]:
    ei, ej = np.array(edges).T + 3
    lo = np.radians(np.array((d - 2.1, e - 2.1)))
    hi = np.radians(np.array((d + 2.1, e + 2.1)))
    bbase = np.radians(np.array(bearing(0., 0., aa)))

    def constraints(z: Vec) -> Vec:
        r = z[0]
        th = np.array((0., z[1], z[2]))
        u = np.column_stack((np.cos(th), np.sin(th)))
        pts = z[5:5 + 3*N].reshape((-1, 3))
        thb = bbase + np.array((0., z[3], z[4]))[OWNV]
        v = np.column_stack((np.cos(thb), np.sin(thb)))
        p = np.concatenate((pts[:, :2], pts[:, 2, None]*v), axis=1)
        w = np.concatenate((np.sqrt(r)*u, np.zeros((3, 2))), axis=1)
        x = np.concatenate((w, p), axis=0)
        dp = pts[:, :2] @ u.T
        return np.concatenate((
            r - np.sum(p*p, axis=1), 1 - np.sum((x[LEFT]-x[RIGHT])**2, axis=1),
            np.sum((x[ei]-x[ej])**2, axis=1) - z[-1],
            (dp[np.arange(N), OWNV, None] - dp).ravel(),
        ))

    th0 = np.radians(np.array((0., 120., 240.)) + rng.normal(0, 2, 3))
    w0 = 0.30 * np.column_stack((np.cos(th0), np.sin(th0)))[OWNV] + rng.normal(0, 0.16, (N, 2))
    x0 = np.column_stack((w0, np.full(N, 0.28)))
    z0 = np.concatenate(((0.311, th0[1], th0[2], radians(d), radians(e)), x0.ravel(), (0.9,)))
    bounds = [(A, C), (radians(90), radians(132)), (radians(228), radians(270)),
              (lo[0], hi[0]), (lo[1], hi[1])] + [(-0.575, 0.575), (-0.575, 0.575), (0.2500001, 0.575)]*N + [(0., 1.)]
    out = minimize(lambda z: -z[-1], z0, method="SLSQP", bounds=bounds,
                   constraints=({"type": "ineq", "fun": constraints},),
                   options={"maxiter": 200, "ftol": 5e-12})
    return (float(out.x[-1]) if min(constraints(out.x)) >= -1e-8 else -1.), out.x


def main() -> None:
    rng = np.random.default_rng(9918)
    p = ArgumentParser(description=__doc__)
    p.add_argument("--quarter", action="store_true")
    quarter = p.parse_args().quarter
    aa = (0., 90., 180., 270.) if quarter else (0., 120., 240., 0.)
    seen: set[tuple[E, ...]] = set()
    fits = 0
    coords = list(product(range(0, 31, 3), range(-60, 61, 6))) if quarter else list(product(range(0, 61, 6), range(-60, 61, 6)))
    rng.shuffle(coords)
    seeds: list[tuple[float, int, int, tuple[E, ...]]] = []
    for d, e in coords[:60]:
        rays = bearing(d, e, aa)
        for edges in candidates(d, e, aa):
            if edges in seen:
                continue
            seen.add(edges)
            angs = [angle(rays[i], rays[j]) for i, j in edges]
            score = min(angs) + 0.2*sum(sorted(angs)[:3]) - 0.5*len(edges)
            seeds.append((score, d, e, edges))
    stdout.write(f"Abstract candidate classes: {len(seeds)}.\n")
    for _, d, e, edges in sorted(seeds, reverse=True)[:8]:
        fits += 1
        val, z = fit(d, e, aa, edges, rng)
        stdout.write(f"Phase ({d},{e}), {edges}: far²={val:.9f}\n")
        if val >= T2:
            stdout.write(f"Numeric candidate: {z.tolist()}\n")
            return
    stdout.write(f"Phase menu pilot done, {fits} distinct attempted lifts.\n")


if __name__ == "__main__":
    main()
