"""Independent finite map audit: true site admission, clique and colour witnesses, SAT."""

import json
from itertools import combinations

import numpy as np

from core import KINDS, IntArray, M, radius, verify
from sample import Sample, known, read
from subset import SUB, colorable, distances, second


def worst(x: IntArray, labels: str) -> int:
    assert len(labels) == len(x) and set(labels) == set("01234")
    lab = np.array(list(map(int, labels)), np.int64)
    assert x.min() > -M and x.max() < M
    top = 0
    for c in range(5):
        h = x[lab == c]
        q = np.sum(h * h, axis=1)
        for i in range(0, len(h), 64):
            d = q[None, :] + q[i : i + 64, None] - 2 * h[i : i + 64] @ h.T
            top = max(top, int(d.max()))
    return top


def replay(s: Sample) -> None:
    i, j = s.i, s.j
    assert list(verify(radius(i, j), KINDS[j], s.basis, s.x)) == s.audit
    assert len(s.clique) == len(set(s.clique)) == 6 and min(s.clique) >= 0 and max(s.clique) < s.n
    assert min(int(np.sum((s.x[a] - s.x[b]) ** 2)) for a, b in combinations(s.clique, 2)) == s.lower
    v, a, b = s.upper
    assert 0 <= b < a < s.n and s.labels[a] == s.labels[b]
    assert int(np.sum((s.x[a] - s.x[b]) ** 2)) == v == worst(s.x, s.labels)
    path = SUB / (s.name + ".json")
    if path.exists():
        n, t, ids = json.loads(path.read_text())
        assert len(set(ids)) == len(ids) == n and min(ids) >= 0 and max(ids) < s.n
        z = s.x[ids]
        assert colorable(distances(z), t, 5000)[0] == "U"
        second(z, t)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("use assertions")
    for f in known():
        s = read(f)
        replay(s)
        print(s.name, s.high, "PASS", flush=True)
