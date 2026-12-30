"""Exact maximal compatible subsets of the old 28-point stencil with four true contacts."""

import json
from itertools import product

import numpy as np

from exact import CONTACTS, ROOT, Q, Z, combinations, dot
from finite import S

# Points as A+B/sqrt(3), with A,B rational four-vectors.
ZERO = (Z,) * 4
V = tuple[Q, ...]
P = tuple[V, V]


def positions() -> list[P]:
    out = [(p, ZERO) for p in CONTACTS]
    for s in (-1, 1):
        for i, j in combinations(range(4), 2):
            u = tuple(
                3 * (a + b) / 4 for a, b in zip(CONTACTS[i][:3], CONTACTS[j][:3], strict=True)
            )
            out.append((u + (s * Q(".258"),), ZERO))
        for r, t in ((Q("-.258"), Q(".5")), (Q(".526"), Q(".2"))):
            for v in CONTACTS:
                out.append(((Z, Z, Z, s * t), tuple(3 * r * q for q in v)))
    return out


def positive(a: Q, b: Q) -> bool:
    if a >= 0 and b >= 0:
        return a + b > 0
    if a <= 0 and b <= 0:
        return False
    return 3 * a * a > b * b if a > 0 else b * b > 3 * a * a


def above(p: P, q: P, t: Q) -> bool:
    x, y = [tuple(a - b for a, b in zip(u, v, strict=True)) for u, v in zip(p, q, strict=True)]
    return positive(dot(x, x) + dot(y, y) / 3 - t * t, 2 * dot(x, y))


def maximal(points: list[P]):
    adj = [
        {j for j, q in enumerate(points) if i != j and not above(p, q, Q(1))}
        for i, p in enumerate(points)
    ]
    assert all(len(adj[i]) == 31 for i in range(4))

    def go(used: set[int], left: set[int], removed: set[int]):
        if not left and not removed:
            yield sorted(used)
            return
        pivot = max(left | removed, key=lambda i: len(left & adj[i]))
        for i in sorted(left - adj[pivot]):
            yield from go(used | {i}, left & adj[i], removed & adj[i])
            left.remove(i)
            removed.add(i)

    yield from go(set(range(4)), set(range(4, len(points))), set())


def one(
    points: list[P],
    ids: list[int],
    t: Q,
    rows: list[list[tuple[Q, Q]]],
    excess,
    sign: int,
    tilt: int,
):
    # Demonstrate by strict scores that all edges avoid each closed cell.
    def check(bias: list[int]) -> bool:
        masks = {}
        for i in ids:
            val = [(a + Q(k, S), b) for (a, b), k in zip(rows[i], bias, strict=True)]
            masks[i] = {
                j for j, (a, b) in enumerate(val) if not any(positive(c - a, d - b) for c, d in val)
            }
        return all(not masks[i] & masks[j] for i, j in excess)

    if check([0] * 5):
        return [0] * 5
    y = np.array([[float(a) + float(b) / np.sqrt(3) for a, b in row] for row in rows])
    d = y[:, :, None] - y[:, None, :]
    i, j = np.array(excess).T
    G = np.maximum(d[i], d[j])
    for c in range(5):
        G[:, c, c] = -5.0
    w = np.zeros(5)
    for k in range(160):
        best = (G + w[None, :, None]).max(1).min(0)
        if min(best - w) > 1.0e-7:
            b = np.rint(w * S).astype(int).tolist()
            if check(b):
                return b
        if max(best - w) < -1.0e-6:
            break
        w = 0.5 * (w + best)
        w -= w[0]
    return None


def main():
    pts = positions()
    t = Q(95, 100)
    edges = {(i, j) for i, j in combinations(range(len(pts)), 2) if above(pts[i], pts[j], t)}
    record = []
    modes = {}
    for s, c in product([1, -1], range(5)):
        rows = []
        for a, b in pts:
            row = [(dot(a, q), dot(b, q)) for q in CONTACTS]
            u, v = row[c - 1] if c else (Z, Z)
            rows.append(row + [(u + Q(3 * s, 5) * a[3], v)])
        modes[s, c] = rows
    for ids in maximal(pts):
        conflicts = [(i, j) for i, j in combinations(ids, 2) if (i, j) in edges]
        for (s, c), rows in modes.items():
            w = one(pts, ids, t, rows, conflicts, s, c)
            if w is not None:
                record.append([ids, s, c, w])
                break
        else:
            raise RuntimeError(ids)
    print(
        "maximal",
        len(record),
        min(len(k[0]) for k in record),
        max(len(k[0]) for k in record),
        "tilted",
        sum(k[2] != 0 for k in record),
    )
    assert len(record) == 405 and all(row[2] == 0 and row[1] == 1 for row in record)
    path = ROOT / "stencil.json"
    if path.exists():
        assert json.loads(path.read_text()) == record
    else:
        path.write_text(json.dumps(record, separators=(",", ":")) + "\n")


if __name__ == "__main__":
    main()
