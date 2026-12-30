"""Fraction-free basis updates for the all-affine margin alternative."""

import json
from math import gcd, lcm

from count import enumerate_labels
from hard import ROOT, geometry


def coordinates(x):
    # Positive scaling of individual comparison rows is immaterial.
    h = []
    for p in x:
        d = lcm(*(q.denominator for q in p))
        v = [int(q * d) for q in p] + [d]
        z = gcd(*v)
        h.append([u // z for u in v])
    return h


def comparisons(x, y):
    # Last label score is zero. Transposed matrix stores columns as rows.
    return [
        [v * (int(a == c) - int(j == c)) for c in range(4) for v in x[i]]
        for i, a in enumerate(y)
        for j in range(5)
        if a != j
    ]


def dot(a, b):
    return sum(u * v for u, v in zip(a, b, strict=True))


def alternative(cols, order=None):
    # Artificial columns supply an identity basis. Once an ordinary basis
    # spans the relation space, choose b equal to its column sum.
    m = len(cols)
    dim = 20
    den = 1
    inv = [[int(i == j) for j in range(dim)] for i in range(dim)]
    basis = [m + j for j in range(dim)]
    rhs = [1] * dim

    def pivot(i, enter, coeff):
        nonlocal den, inv, basis, rhs
        u = coeff[i]
        sign = 1 if u > 0 else -1
        b = inv[i]
        r = rhs[i]
        # All new entries have common denominator |det B'|.
        old = den * sign
        for j, c in enumerate(coeff):
            if j != i:
                inv[j] = [(u * a - c * t) // old for a, t in zip(inv[j], b, strict=True)]
                rhs[j] = (rhs[j] * u - r * c) // old
        if sign < 0:
            inv[i] = [-a for a in b]
            rhs[i] = -r
        basis[i] = enter
        den = abs(u)

    for enter in range(m) if order is None else order:
        a = cols[enter]
        i = next((i for i in range(dim) if basis[i] >= m and dot(a, inv[i])), None)
        if i is None:
            continue
        pivot(i, enter, [dot(a, r) for r in inv])
        if max(basis) < m:
            break
    assert max(basis) < m
    rhs = [den] * dim
    for _ in range(1200):
        price = list(map(sum, zip(*inv, strict=True)))
        enter = min((i for i in range(m) if i not in basis), key=lambda i: dot(cols[i], price))
        if dot(cols[enter], price) >= den:
            enter = None
        if enter is None:
            div = gcd(*price)
            return [q // div for q in price], None
        coeff = [dot(row, cols[enter]) for row in inv]
        leave = None
        for j, t in enumerate(coeff):
            if t <= 0:
                continue
            if leave is None:
                leave = j
                continue
            r = rhs[j] * coeff[leave] - t * rhs[leave]
            if r < 0 or (r == 0 and basis[j] < basis[leave]):
                leave = j
        if leave is None:
            vals = [(enter, den)] + [(s, -v) for s, v in zip(basis, coeff, strict=True) if v < 0]
            div = gcd(*(a for _, a in vals))
            return None, [[i, a // div] for i, a in vals]
        pivot(leave, enter, coeff)
    raise RuntimeError("pivot limit")


def verify(cols, proof):
    w, stress = proof
    if w is not None:
        assert stress is None and len(w) == 20 and all(dot(row, w) > 0 for row in cols)
        return
    assert len(stress) <= 21 and min(a for _, a in stress) > 0
    assert all(0 <= i < len(cols) for i, a in stress)
    assert all(sum(a * cols[i][j] for i, a in stress) == 0 for j in range(20))


if __name__ == "__main__":
    import time

    row = json.loads((ROOT / "hard.json").read_text())["5"]
    pts, _ = geometry(row)
    x = coordinates(pts)
    t = time.process_time()
    for i, y in enumerate(enumerate_labels(row, 12)):
        a = comparisons(x, y)
        d = alternative(a)
        verify(a, d)
        print(i, 0 if not d[1] else len(d[1]), round(time.process_time() - t, 3))
