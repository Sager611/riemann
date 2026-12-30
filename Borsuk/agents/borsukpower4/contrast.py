"""Verify matching upper and lower bounds for the restricted frames by rational evaluation."""

import json
from fractions import Fraction as Q
from itertools import product

from hard import ROOT, Z, colour, dot, floor, geometry, sq


def validate(k: int):
    row = json.loads((ROOT / "hard.json").read_text())[str(k)]
    x, edges = geometry(row)
    opt = sq(x[row[2]], x[row[3]])
    centred, frames = json.loads((ROOT / "ablation.json").read_text())[str(k)]
    assert all(v[-1] == 0 for v in centred)
    lab = colour(x, centred)
    assert max(d for d, i, j in edges if lab[i] == lab[j]) == opt
    assert [a[0] for a in frames] == (
        [[0, 1]] if k == 5 else [list(m) for m in product(range(5), (1, -1))]
    )
    values = []
    for (j, s), S, w, (u, group) in frames:
        p = x[:5] if k == 5 else x[:4] + [(x[j - 1][:3] if j else (Z,) * 3) + (Q(3 * s, 5),)]
        assert len(w) == len(u) == len(group) == 5 and S > 0
        score = [[dot(v, a) for a in p] for v in x]

        def winners(offset, score=score, S=S):
            result = []
            for t in score:
                h = [v + Q(b, S) for v, b in zip(t, offset, strict=True)]
                result.append({i for i in range(5) if h[i] == max(h)})
            return result

        r = winners([0] * 5)
        raw = next(d for d, a, b in edges if r[a] & r[b])
        c = winners(w)
        high = next(d for d, a, b in edges if c[a] & c[b])
        c = winners(u)
        assert all(i in c[a] and i in c[b] for i, (a, b) in enumerate(group))
        low = min(sq(x[a], x[b]) for a, b in group)
        assert low == high and low >= opt
        values.append(high)
        print(
            k,
            j,
            s,
            floor(raw),
            floor(high),
            high == opt,
            all(len(c[a]) == len(c[b]) == 1 for a, b in group),
        )
    print(k, "best", floor(min(values)), min(values) == opt, flush=True)


if __name__ == "__main__":
    for k in (4, 5):
        validate(k)
