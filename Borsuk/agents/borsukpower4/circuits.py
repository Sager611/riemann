"""Recover exact primitive positive dependences in discarded label branches."""

import json
from collections import Counter
from fractions import Fraction as Q
from itertools import permutations
from math import gcd, lcm
from pathlib import Path

ROOT = Path(__file__).resolve().parent
S = 10**9
Row = list[int]
if not __debug__:
    raise RuntimeError("use assertions")


def normal(pt: Row, i: int, j: int) -> Row:
    return [v * (int(i == b) - int(j == b)) for b in range(4) for v in [*pt, S]]


def kernel(rows: list[Row]) -> list[int]:
    # First independent comparisons have positive rank; last one is dependent.
    p = len(rows)
    A = [list(map(Q, v)) for v in zip(*rows, strict=True)]
    assert 2 <= p <= 21 and len(A) == 20
    for j in range(p - 1):
        a = next(i for i in range(j, 20) if A[i][j])
        A[a], A[j] = A[j], A[a]
        A[j] = [v / A[j][j] for v in A[j]]
        for k in range(20):
            if k != j and A[k][j]:
                A[k] = [u - v * A[k][j] for u, v in zip(A[k], A[j], strict=True)]
    sol = [-row[-1] for row in A[: p - 1]] + [Q(1)]
    m = lcm(*(q.denominator for q in sol))
    w = [int(a * m) for a in sol]
    assert min(w) > 0 and gcd(*w) == 1
    assert all(
        sum(a * b for a, b in zip(w, col, strict=True)) == 0 for col in zip(*rows, strict=True)
    )
    return w


def audit(x: list[Row], support: list[Row]) -> tuple[Row, str]:
    cells = sorted({c for s, i, j in support for c in (i, j)})
    assert all(0 <= s < len(x) and 0 <= i < 5 and 0 <= j < 5 and i != j for s, i, j in support)
    fixed = {s: i for s, i, j in support}
    assert all(i == fixed[s] for s, i, j in support)
    w = kernel([normal(x[s], i, j) for s, i, j in support])
    for c in cells:
        for j in range(5):
            assert (
                sum(
                    a * (int(b == c) - int(d == c)) * ([*x[i], S][j])
                    for a, (i, b, d) in zip(w, support, strict=True)
                )
                == 0
            )
    arcs = Counter((i, j) for s, i, j in support)
    # Canonical cell digraph under colour permutations; entries count comparisons.
    code = min(
        "".join(str(arcs[a, b]) for a in order for b in order) for order in permutations(cells)
    )
    return w, f"{len(cells)}:{len(support)}:{len(fixed)}:{code}"


def main():
    types = Counter()
    report = {}
    for f in sorted((ROOT / "results").glob("*.json")):
        data = json.loads(f.read_text())
        if not data[5]:
            continue
        x = json.loads((ROOT / "bank" / f.name).read_text())[2]
        for j, support in enumerate(data[5]):
            w, code = audit(x, support)
            types[code] += 1
            report[f"{f.stem}:{j}"] = [code, support, w]
    print("types", len(types), "total", len(report))
    for k, n in sorted(types.items()):
        print(n, k)
    path = ROOT / "circuits.json"
    if path.exists():
        assert report == json.loads(path.read_text())
    else:
        path.write_text(json.dumps(report, separators=(",", ":")) + "\n")


if __name__ == "__main__":
    main()
