"""Independent exact replay of all five-contact optimal partitions and sampled four-contact branches."""

import gzip
import json
from collections import Counter
from itertools import permutations
from math import gcd, lcm

from audit import ROOT, labels, verify
from circuits import kernel

if not __debug__:
    raise RuntimeError("use assertions")


def partitions(g: list[int]):
    # Recreate the specified restricted-growth order using frozensets.
    full = set(range(len(g)))
    nbr = [{i for i in full if a & (1 << i)} for a in g]
    y = [-1] * len(g)

    def visit(unseen: set[int], count: int):
        if not unseen:
            yield y.copy()
            return
        score = {}
        for i in unseen:
            invalid = {y[j] for j in nbr[i] - unseen}
            if len(invalid) == 5:
                return
            score[i] = (len(invalid), len(unseen & nbr[i]), -i)
        i = max(score, key=score.get)
        banned = {y[j] for j in nbr[i] - unseen}
        rest = unseen - {i}
        for c in range(min(count + 1, 5)):
            if c in banned:
                continue
            y[i] = c
            yield from visit(rest, max(count, c + 1))
        y[i] = -1

    yield from visit(full, 0)


def code(h, support, weights):
    cells = sorted({c for v, i, j in support for c in (i, j)})
    assert all(0 <= i < 5 and 0 <= j < 5 and i != j and 0 <= v < len(h) for v, i, j in support)
    assert min(weights) > 0 and len(weights) == len(support) <= 5 * (len(cells) - 1) + 1
    for a in range(5):
        for j in range(5):
            assert (
                sum(
                    t * h[v][j] * (int(i == a) - int(b == a))
                    for (v, i, b), t in zip(support, weights, strict=True)
                )
                == 0
            )
    arcs = Counter((i, j) for _, i, j in support)
    canonical = min(tuple(arcs[i, j] for i in c for j in c) for c in permutations(cells))
    return (len(cells), len(support), len({i for i, _, _ in support})), canonical


def check(k: str, row: list):
    hom, g, d, opt = verify(int(k), row, json.loads((ROOT / f"essential{k}.json").read_text()))
    h = [tuple(v // gcd(*p) for v in p) for p in hom]
    for (a, b), length in d.items():
        if length == opt:
            g[a] &= ~(1 << b)
            g[b] &= ~(1 << a)
    n = len(h)
    cases = Counter()
    codes = Counter()
    rank_done = set()
    unique = set()
    if k == "5":

        def records():
            with gzip.open(ROOT / "all5.jsonl.gz", "rt") as f:
                for y, line in zip(partitions(g), f, strict=True):
                    w, proof = json.loads(line)
                    if w is not None:
                        a = [w[5 * i : 5 * i + 5] for i in range(4)] + [[0] * 5]
                        yield y, a, [], []
                    else:
                        c = []
                        for j, t in proof:
                            i, r = divmod(j, 4)
                            rival = r + int(r >= y[i])
                            c.append([i, y[i], rival])
                        yield y, [], c, [t for _, t in proof]
    else:

        def records():
            scale = lcm(*(q for p in row[0] for _, q in p), 10**12)
            [tuple(v * scale // p[-1] for v in p) for p in h]
            for y, w, c, weight in json.loads((ROOT / "hardstress.json").read_text())["4"]:
                if weight:
                    weight = [
                        a * (scale // h[v][-1]) for a, (v, _, _) in zip(weight, c, strict=True)
                    ]
                yield y, w, c, weight

    for y, w, c, weight in records():
        assert len(y) == n and set(y) == set(range(5))
        assert not any(y[i] == y[j] for (i, j), length in d.items() if length > opt)
        key = tuple(tuple(i for i, t in enumerate(y) if t == a) for a in range(5))
        assert tuple(sorted(key)) not in unique
        unique.add(tuple(sorted(key)))
        if w:
            assert labels(h, w) == y
            cases["realizable"] += 1
        else:
            assert all(y[v] == i for v, i, j in c)
            shape, arcs = code(h, c, weight)
            cases[shape] += 1
            codes[(shape, arcs)] += 1
            signature = tuple(tuple(z) for z in c)
            if signature not in rank_done:
                mat = [
                    [val * (int(i == r) - int(j == r)) for r in range(4) for val in h[v]]
                    for v, i, j in c
                ]
                kernel(mat)
                rank_done.add(signature)
    print(
        k, "total", len(unique), "distinct stress supports", len(rank_done), dict(cases), flush=True
    )
    records = [[*s, list(a), v] for (s, a), v in sorted(codes.items())]
    print("types", len(records))
    return records


if __name__ == "__main__":
    data = json.loads((ROOT / "hard.json").read_text())
    out = {k: check(k, row) for k, row in data.items()}
    path = ROOT / "balance.json"
    if path.exists():
        assert out == json.loads(path.read_text())
    else:
        path.write_text(json.dumps(out, separators=(",", ":")) + "\n")
