"""Exact four-contact geometry and B(0.365) inputs."""

from collections.abc import Iterable, Sequence
from fractions import Fraction as Q
from itertools import combinations, permutations
from pathlib import Path

Vec = tuple[Q, ...]
Site = tuple[Q, Q, Q, Q, Q]
ROOT = Path(__file__).resolve().parent
FILES = ROOT.parent / 't4dep/aws/band0365'
EDGES = tuple(combinations(range(4), 2))
CAP = Q(-7, 32)


def need(value: bool, message: str) -> None:
    if not value:
        raise ValueError(message)


def dot(x: Iterable[Q], y: Iterable[Q]) -> Q:
    return sum((a * b for a, b in zip(x, y, strict=True)), Q(0))


def sub(x: Sequence[Q], y: Sequence[Q]) -> Vec:
    return tuple(a - b for a, b in zip(x, y, strict=True))


def reflect(x: Vec, n: Vec) -> Vec:
    return sub(x, tuple(2 * dot(x, n) / dot(n, n) * a for a in n))


def contacts() -> tuple[Vec, ...]:
    a, b, c, d = (tuple(map(Q, v)) for v in
                  ((1, 1, 1, 0), (1, -1, -1, 0), (-1, 1, -1, 0), (-1, -1, 1, 0)))
    c = reflect(c, (Q(1), Q(1), Q(1, 500), Q(0)))
    d = reflect(d, (Q(1), Q(-1), Q(1, 700), Q(0)))
    return a, b, c, d


def solve(matrix: Sequence[Sequence[Q]], y: Sequence[Q]) -> Vec:
    a = [[*row, v] for row, v in zip(matrix, y, strict=True)]
    for k in range(len(a)):
        i = next(i for i in range(k, len(a)) if a[i][k])
        a[k], a[i] = a[i], a[k]
        a[k] = [x / a[k][k] for x in a[k]]
        for i in range(len(a)):
            if i != k:
                a[i] = [x - a[i][k] * z for x, z in zip(a[i], a[k], strict=True)]
    return tuple(row[-1] for row in a)


def tetra(q: tuple[Vec, ...], r: Q) -> tuple[Vec, tuple[Q, ...]]:
    mat = (*(tuple(p[j] for p in q) for j in range(3)), (Q(1),) * 4)
    zero_affine = (Q(0), Q(0), Q(0), Q(1))
    w = solve(mat, zero_affine)
    need(tuple(dot(row, w) for row in mat) == zero_affine, 'contact weights')
    depths = []
    for i in range(4):
        face = tuple(p[:3] for j, p in enumerate(q) if i != j)
        c = solve(face, (Q(1),) * 3)
        need(all(dot(p, c) == 1 for p in face), 'facet equation')
        depths.append(r / (3 * dot(c, c)))
    return w, tuple(depths)


def canonical(q: tuple[Vec, ...], r: Q) -> tuple[tuple[Vec, ...], Vec]:
    choices = []
    for p in permutations(q):
        edges = (sub(p[i], p[j]) for i, j in EDGES)
        s = tuple(1 - r * dot(e, e) / 3 for e in edges)
        if s[5] == max(s) and s[1] == max(s[1:5]):
            choices.append((p, s))
    need(len(choices) == 1, 'canonical labelling must be unique')
    return choices[0]


def token(q: str) -> Q:
    if '0x' not in q.lower():
        return Q(q)
    mantissa, exponent = q.lower().split('p')
    hi, _, lo = mantissa.lstrip('-').removeprefix('0x').partition('.')
    n = Q(int(hi + lo, 16), 16 ** len(lo)) * Q(2) ** int(exponent)
    return -n if q.startswith('-') else n


def rule(path: Path) -> tuple[tuple[Vec, ...], tuple[Site, ...]]:
    t = iter(path.read_text().split())
    height, _, _, _, nv = (next(t) for _ in range(5))
    need(token(height) == Q(1, 2) and nv == '7', 'file height / vertices')
    v = tuple(tuple(token(next(t)) for _ in range(6)) for _ in range(7))
    need(not any(v[0]) and all(0 < max(row) < 1 for row in v[1:]), 'cone vertices')
    need(next(t) == 'sites' and next(t) == '5', 'expected 5 constant sites')
    scores = []
    for i in range(5):
        c1, c2, c3, beta, b = (token(next(t)) for _ in range(5))
        need(next(t) == str(i), 'site colour')
        scores.append((c1, c2, c3, beta, b))
    need(next(t) == '-1' and next(t, None) is None, 'expected all within-cell pairs')
    return v, tuple(scores)


def active_rule(s: Vec) -> tuple[str, tuple[Site, ...]]:
    order = sorted(range(6), key=s.__getitem__)
    need(len(set(s)) == 6, 'defect order must be strict')
    matches = []
    for i in range(30):
        path = FILES / f'c{i:02d}.in'
        v, sites = rule(path)
        support = [{j for j, a in enumerate(row) if a == max(row)} for row in v[1:]]
        if all(support[k-1] == set(order[-k:]) for k in range(1, 7)):
            for k, row in enumerate(v[1:]):
                need(all(a == 0 for j, a in enumerate(row) if j not in support[k]),
                     'generator must be a multiple of a Kuhn vertex')
            matches.append((path.stem, sites))
    need(len(matches) == 1, 'one cone for strict order')
    return matches[0]
