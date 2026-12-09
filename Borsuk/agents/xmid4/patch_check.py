"""Replay the first c04a rejected patch, no direction or shape refinement."""

from collections.abc import Iterator
from dataclasses import dataclass
from fractions import Fraction as Q
from itertools import product
from math import isqrt
from pathlib import Path
from sys import argv

from check import EDGES, FILES, ROOT, Vec, dot, need, sub, token

Matrix = tuple[Vec, ...]
HS = tuple[Vec, Q, Q]


def take(t: Iterator[str], n: int) -> Vec:
    return tuple(token(next(t)) for _ in range(n))


def gram(s: Vec) -> Matrix:
    edges = dict(zip(EDGES, (1 - a for a in s), strict=True))

    def q(i: int, j: int) -> Q:
        return Q(0) if i == j else edges[min(i, j), max(i, j)]

    axes = range(1, 4)
    e = tuple(tuple((q(0, i) + q(0, j) - q(i, j)) / 2 for j in axes) for i in axes)
    a, b, c = e[0]
    d, f, g = e[1][1], e[1][2], e[2][2]
    det = a*(d*g-f*f) - b*(b*g-c*f) + c*(b*f-c*d)
    need(a > 0 and a*d > b*b and det > 0, 'non-PD Gram')
    return e


def read_cone(path: Path) -> tuple[tuple[Matrix, tuple[HS, ...]], ...]:
    t = iter(path.read_text().split())
    frame, sig = take(t, 2)
    maxpatch, verbose, n = (int(next(t)) for _ in range(3))
    need(frame == Q(1, 2) and sig == Q(1, 256) and n == 7, 'frame and vertices')
    need(maxpatch > 0 and verbose == 0, 'input header')
    es = tuple(gram(take(t, 6)) for _ in range(n))
    need(next(t) == 'sitesv' and next(t) == '5', 'expected sitesv')
    cs = []
    for k in range(5):
        cs.append(take(t, 3))
        need(next(t) == str(k), 'labels')
    ans = []
    for e in es:
        m, b = take(t, 2)
        half: list[HS] = [((Q(0),) * 3, Q(-1), frame)]
        for c in cs[1:]:
            mj, bj = take(t, 2)
            half.append((sub(cs[0], c), m - mj, b - bj))
        ans.append((e, tuple(half)))
    need(next(t) == '-1' and next(t, None) is None, 'end of input')
    return tuple(ans)


@dataclass(frozen=True)
class Cand:
    th: Vec
    ref: Vec
    affine_mu: tuple[Vec, ...]

    @classmethod
    def parse(cls, line: str) -> 'Cand':
        t = iter(line.split())
        need(next(t) == 'C' and next(t) == 'th', 'candidate header')
        th = take(t, 5)
        need(th[0] == 0 and min(th) >= 0 and sum(th) > 0, 'ball multipliers')
        need(next(t) == 'd0', 'd0')
        ref = take(t, 4)
        need(next(t) == 'nh' and next(t) == '5', 'halfspace count')
        mu = []
        for _ in range(5):
            need(next(t) == '|', 'candidate separator')
            mu.append(take(t, 5))
        need(next(t, None) is None, 'end of candidate')
        return cls(th[1:], ref, tuple(mu))

    def bound(self, e: Matrix, hs: tuple[HS, ...], v: Vec) -> Q:
        mu = tuple(a[0] + dot(a[1:], sub(v, self.ref)) for a in self.affine_mu)
        need(min(mu) >= 0, 'halfspace multipliers')
        d = tuple(v[i] + dot(mu, (s[0][i] for s in hs)) for i in range(3))
        u = sub(tuple(2 * x for x in self.th[1:]), d)
        z = v[3] + dot(mu, (s[1] for s in hs))
        eps = tuple(e[i][i] for i in range(3))
        th = sum(self.th, Q(0))
        const = dot(d, eps)/2 + th - dot(self.th[1:], eps) + dot(mu, (s[2] for s in hs))
        return const + (bilinear(e, u, u) + z*z) / (4*th)


def bilinear(e: Matrix, a: Vec, b: Vec) -> Q:
    return dot(a[:3], (dot(row, b[:3]) for row in e))


def replay(path: Path) -> None:
    verts = read_cone(FILES.parent / 'band03625b/c04a.in')
    rows = path.read_text().splitlines()
    need(len(rows) == 11, 'one patch expected')
    t = rows[7].split()
    need(t[0] == 'T' and len(t) == 7, 'T header')
    a, b, c, d, f, g = map(token, t[1:])
    need(all(x > 0 for x in (a, d, g)), 'invertible T')
    mat = ((a, b, c), (Q(0), d, f), (Q(0), Q(0), g))
    patch = rows[8].split()
    m = (Q(1), Q(95, 256), Q(-255, 256), Q(-57, 256))
    sig = Q(1, 256)
    need(patch[:4] == ['L', '0', '0', '0'] and len(patch) == 10, 'cap patch')
    need(tuple(map(token, patch[4:9])) == (*m, sig), 'named failed cube only')
    need(patch[9] == '7', 'patch depth')
    cp, cm = map(Cand.parse, rows[9:])

    def direction(v: Vec) -> Vec:
        return (*(dot(row, v[:3]) for row in mat), v[3])

    cen = direction(m)
    worst = Q(-1)
    for e, half in verts:
        n2 = bilinear(e, cen, cen) + cen[3]**2
        t2 = n2 * 10**18
        n = Q(1 + isqrt(t2.numerator // t2.denominator), 10**9)
        need(n*n >= n2 > 0, 'centre norm enclosure')
        for offsets in product((-sig, sig), repeat=3):
            off = (a + b for a, b in zip(m[1:], offsets, strict=True))
            w = direction((m[0], *off))
            ip = bilinear(e, cen, w) + cen[3]*w[3]
            need(ip >= 0, 'nonnegative tangent numerator')
            bound = cp.bound(e, half, w) + cm.bound(e, half, tuple(-x for x in w))
            worst = max(worst, bound - ip / n)
    need(worst < -Q(1, 1024), 'no strict patch certificate')
    print(f'c04a cap, 56 corners: residual exact < -1/1024 (~{float(worst):.9f})')


if __name__ == '__main__':
    replay(Path(argv[1]) if len(argv) == 2 else ROOT / 'patch_data.txt')
