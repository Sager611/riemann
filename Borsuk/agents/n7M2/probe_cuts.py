"""Probe the inherited assignment; print only independently checked common hits."""

# ruff: noqa: INP001
import sys
from functools import reduce
from itertools import combinations, product
from math import isqrt, sqrt
from operator import or_
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "n7M"))
from check_restricted import (  # noqa: E402
    Q,
    Ray,
    UnverifiedCut,
    check_caps,
    dot,
    load,
    neg,
    solve,
)

ALL = 127
BASE = (3, 5, 25, 81, 49)
PROBE = (-100000000, 24428128, 6733079, 44728865, -26175269, 7155663, 43129534)


def slack(q: Ray, r: Ray) -> int:
    """Positive exactly when q hits the open cap about the raw centre r."""
    d = dot(q, r)
    return (625 * d) ** 2 - 433**2 * dot(q, q) * dot(r, r) if d > 0 else -1


def common(rays: list[Ray]) -> Ray | None:
    """Try each centre subset's affine projection, replay its integer probe exactly."""
    scale = 10**16
    v = [tuple(Q(z * scale, isqrt(dot(r, r) * scale**2)) for z in r) for r in rays]
    g = [[sum(a * b for a, b in zip(r, s, strict=True)) for s in v] for r in v]
    for size in range(len(rays), 0, -1):
        for x, *rest in combinations(range(len(rays)), size):
            h = [g[x][x] - g[y][x] for y in rest]
            a = [[g[y][z] - g[y][x] - g[x][z] + g[x][x] for z in rest] for y in rest]
            t = solve(a, h)
            if t is None:
                continue
            pt = [v[x][j] + sum(w * (v[y][j] - v[x][j]) for y, w in zip(rest, t, strict=True))
                  for j in range(6)]
            raw = tuple(round(xj * 10**10) for xj in pt)
            q = (*raw, -sum(raw))
            if all(slack(q, r) > 0 for r in rays):
                return q
    return None


def five_cut(rr: dict[tuple[str, int], Ray], core: int) -> None:
    """Screen one five-private-label core; only a checked positive probe counts."""
    out = [1 << j for j in range(7) if not core & (1 << j)]
    keys = [k for k in rr if (k[1] & ~core) in out]
    norms = [sqrt(dot(rr[k], rr[k])) for k in keys]
    g = [[dot(rr[k], rr[l]) / (nk * nl) for l, nl in zip(keys, norms, strict=True)]
         for k, nk in zip(keys, norms, strict=True)]
    choices = [[i for i, k in enumerate(keys) if k[1] & ~core == o] for o in out]
    finalists = 0
    for ids in product(*choices):
        picked = tuple(keys[i] for i in ids)
        if (reduce(or_, (m for _, m in picked)) != ALL
                or not any(t == "w" for t, _ in picked)
                or not any(t == "z" and m.bit_count() == 3 for t, m in picked)):
            continue
        if any(sum(g[i][j] for i, j in combinations(s, 2)) <= (len(s)**2 * (433/625)**2 - len(s))/2
               for n in range(2, 6) for s in combinations(ids, n)):
            continue
        finalists += 1
        q = common([rr[k] for k in picked])
        if q is not None:
            print("five-hit", core, picked, q, min(slack(q, rr[k]) for k in picked))
            print("five-probe hits", [k for k, r in rr.items() if slack(q, r) > 0])
            return
    print("five-hit not found", core, "exact proposals", finalists)


def main() -> None:
    """Diagnose the earliest open DFS branch and old mixed-mask family."""
    rows = [(neg(r), m) for r, m in load(ROOT / "n7ineq" / "strong.json", {2, 3, 4, 5}, {2, 3})]
    labels = [("z" if i < 126 else "w", m) for i, (_, m) in enumerate(rows)]
    rr = {k: r for k, (r, _) in zip(labels, rows, strict=True)}
    print("old probe", [(k, slack(PROBE, rr[k]) > 0) for k in [("z", m) for m in BASE[:-1]] + [("w", 49)]])
    try:
        check_caps(rows)
    except UnverifiedCut as err:
        q = common([rows[i][0] for i in err.indices])
        print("first unverified", [labels[i] for i in err.indices], q)
        if q is not None:
            print("four-probe hits", [k for k, r in rr.items() if slack(q, r) > 0])
    five_cut(rr, 17)
    try:
        check_caps(rows[:126])
    except UnverifiedCut as err:
        print("Boolean first unverified", [labels[i] for i in err.indices], common([rows[i][0] for i in err.indices]))
    test = (BASE, (3, 5, 81, 57))
    for masks in test:
        if reduce(or_, masks) != ALL:
            raise ValueError("incomplete union")
        for key in product(*[[(t, m) for t in ("z", "w") if (t, m) in rr] for m in masks]):
            q = common([rr[k] for k in key])
            if q is not None:
                print(key, q, min(slack(q, rr[k]) for k in key))


if __name__ == "__main__":
    main()
