"""Numerical diagnostic: compare the normal-only centre on two contact lenses."""

from itertools import combinations, product
from pathlib import Path
from collections.abc import Iterator
import json
import numpy as np
from numpy.typing import NDArray

Arr = NDArray[np.float64]
LAM = 0.92
REG: Arr = np.array([(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)]) / np.sqrt(3)


def sets(rng: np.random.Generator) -> Iterator[tuple[float, Arr]]:
    for r in (0.317, 0.33, 0.34, 0.35, 0.36, 0.365, 0.372, 0.375):
        yield r, REG * np.sqrt(r)
    # Edges (opposite pairs) 0.901, sqrt(8*0.34 - 1 - 0.901^2), 1.
    edge2 = 0.901**2
    yield 0.34, REG * np.sqrt(3 * np.array([0.34 - edge2/4, 0.34 - (8*0.34 - 1 - edge2)/4, 0.34 - 1/4]))
    for r in np.linspace(0.317, 0.37, 12):
        hits = 0
        for _ in range(7000):
            p = REG + rng.normal(0, rng.choice([0.05, 0.18, 0.42]), (4, 3))
            p *= np.sqrt(r / np.sum(p*p, axis=1))[:, None]
            if np.max(np.sum((p[:, None] - p)**2, axis=2)) > 1:
                continue
            if np.min(np.linalg.solve(np.vstack((p.T, np.ones(4))), [0, 0, 0, 1])) <= 0:
                continue
            yield float(r), p
            hits += 1
            if hits == 50:
                break


def nearest(p: Arr) -> tuple[int, Arr, float]:
    best = (0, np.zeros(3), np.inf)
    for j in range(len(p)):
        f = np.delete(p, j, axis=0)
        e = np.cross(f[1] - f[0], f[2] - f[0])
        e /= np.linalg.norm(e)
        if e @ f[0] > 0:
            e = -e
        d = -float(e @ f[0])
        if d < best[2]:
            best = j, e, d
    return best


def lens(r: float, p: Arr, iset: list[int], y: Arr) -> tuple[float, Arr]:
    # Spheres active at a maximum. Their equality differences are linear;
    # maximize the objective on that sphere in the affine nullspace.
    c = np.vstack((np.zeros(3), p[iset]))
    radii2 = np.r_[r, np.ones(len(iset))]
    const = np.sum(c*c, axis=1) - radii2
    best = -np.inf, np.zeros(4)
    for count in range(1, len(c) + 1):
        for indices in combinations(range(len(c)), count):
            inds = list(indices)
            cc = c[inds]
            a = 2 * (cc[1:] - cc[0])
            b = const[inds[1:]] - const[inds[0]]
            if a.size:
                inv = np.linalg.pinv(a, rcond=1e-12)
                normal = inv @ (b - a @ cc[0])
                if np.linalg.norm(a @ normal - b + a @ cc[0]) > 1e-8:
                    continue
                u = (np.eye(3) - inv @ a) @ (cc[0] - y / LAM)
            else:
                normal = np.zeros(3)
                u = cc[0] - y / LAM
            rad2 = radii2[inds[0]] - normal @ normal
            if rad2 < -1e-9:
                continue
            h = np.sqrt(max(0, rad2))
            # Test both stationary ends. With u=0 the free perpendicular
            # direction suffices for the unconstrained sphere test.
            for sign in (-1, 1) if np.linalg.norm(u) > 1e-10 else (0,):
                x = cc[0] + normal + (sign*h/np.linalg.norm(u))*u if sign else cc[0] + normal
                z = h if not sign else 0.0
                if np.max(np.sum((x-c)**2, axis=1) + z*z - radii2) > 1e-9:
                    continue
                val = float(np.sum((LAM*x-y)**2) + (LAM*z)**2)
                if val > best[0]:
                    best = val, np.r_[x, z]
    return best


def main() -> None:
    worst = [{"val": 0.0}, {"val": 0.0}]
    count = 0
    overs = [0, 0]
    for r, p in sets(np.random.default_rng(12356)):
        j, e, d = nearest(p)
        delta = np.sqrt(r-d*d) - LAM*np.sqrt(r)
        c = -max(0, d-delta)*e
        for i, test in product(range(4), range(2)):
            if i == j:
                continue
            val, x = lens(r, p, [i, j] if test == 0 else list(range(4)), p[i]-c)
            if val > 1:
                overs[test] += 1
            if val > worst[test]["val"]:
                worst[test] = dict(val=val, r=r, d=d, i=i, j=j, p=p.tolist(), x=x.tolist())
        count += 1
    print(f"numerical {count} tetrahedra, mixed excess counts {overs}")
    for details in worst:
        print(json.dumps(details))
    Path(__file__).with_name("normal_cases.json").write_text(json.dumps(worst, indent=2) + "\n")


if __name__ == "__main__":
    main()
