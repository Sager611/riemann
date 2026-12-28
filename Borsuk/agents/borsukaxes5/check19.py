#!/usr/bin/env python3
"""1+2+3 lower certificate. Outward fixed-point arithmetic and finite enumeration."""

from __future__ import annotations

from dataclasses import dataclass
from math import isqrt
from pathlib import Path
from sys import stdout

S = 10**12
N = 19
SIZE = 6
TOP = S // 3 + 1
MAX = 500
MIN_STEP = 100
ORDER = 12
Triplet = tuple[int, int, int]
Link = tuple[int, int, int, int, int]
Data = tuple[tuple[int, ...], ...]


class _RejectedError(ArithmeticError):
    """Invalid finite or interval evidence."""


def _need(*, ok: bool) -> None:
    if not ok:
        raise _RejectedError


@dataclass(frozen=True)
class Iv:
    """Closed fixed-point enclosure."""

    lo: int
    h: int

    def __neg__(self) -> Iv:
        """Apply the operation with outward bounds."""
        return Iv(-self.h, -self.lo)

    def __add__(self, b: Iv) -> Iv:
        """Apply the operation with outward bounds."""
        return Iv(self.lo + b.lo, self.h + b.h)

    def __sub__(self, b: Iv) -> Iv:
        """Apply the operation with outward bounds."""
        return self + (-b)

    def __mul__(self, b: Iv) -> Iv:
        """Apply the operation with outward bounds."""
        vals = (self.lo * b.lo, self.lo * b.h, self.h * b.lo, self.h * b.h)
        return Iv(min(vals) // S, -(-max(vals) // S))

    def recip(self) -> Iv:
        """Positive reciprocal."""
        _need(ok=self.lo > 0)
        return Iv(S * S // self.h, -(-S * S // self.lo))

    def sqrt(self) -> Iv:
        """Nonnegative root."""
        _need(ok=self.lo >= 0)
        return Iv(isqrt(S * self.lo), isqrt(S * self.h) + 1)


def _int(n: int) -> Iv:
    return Iv(n * S, n * S)


def _cs(j: int) -> tuple[Iv, Iv]:
    h = Iv(S // 2, S // 2)
    s = _int(3).sqrt() * h
    return ((_int(1), _int(0)), (-h, s), (-h, -s))[j % 3]


def _action(index: int) -> Triplet:
    _need(ok=0 <= index < ORDER)
    return index // 4, 1 - 2 * (index // 2 % 2), 1 - 2 * (index % 2)


def _label(index: int, b: int) -> int:
    rot, f, g = _action(index)
    return (0, 1 + (g < 0), 1 + (g > 0), *((rot + f * j) % 3 + 3 for j in range(3)))[b]


def _act(index: int, x: tuple[Iv, ...]) -> tuple[Iv, ...]:
    rot, f, g = _action(index)
    c, s = _cs(rot)
    y = x[4] if f > 0 else -x[4]
    return (x[0], x[1], x[2] if g > 0 else -x[2], c * x[3] - s * y, s * x[3] + c * y)


def _sites(raw: Data, r: Iv) -> list[tuple[Iv, ...]] | None:
    m = (_int(2) * r).recip() - _int(1)
    sites: list[tuple[Iv, ...]] = []
    for j, cap, sig, u, v, t, x, y in raw:
        _need(ok=j in range(3) and cap in {-1, j})
        a, b = _cs(j)
        # The first plane direction is projected onto J p_j before normalization.
        boxu, boxv, boxt, boxx, boxy = (Iv(h * 1000, h * 1000) for h in (u, v, t, x, y))
        tangent = a * boxv - b * boxu
        w = (tangent, boxt, boxx, boxy)
        norm = sum((h * h for h in w), _int(0)).sqrt()
        s = m if cap >= 0 else Iv(min(m.lo, 1000 * sig), min(m.h, 1000 * sig))
        _need(ok=0 <= s.lo <= s.h < S)
        factor = (_int(1) - s * s).sqrt() * norm.recip()
        z = tangent * factor
        p = (
            -s * a - z * b,
            -s * b + z * a,
            boxt * factor,
            boxx * factor,
            boxy * factor,
        )
        if (
            cap < 0
            and (
                m
                - s * Iv(-S // 2, -S // 2)
                - _cs(1)[1] * Iv(0, max(abs(z.lo), abs(z.h)))
            ).lo
            < 0
        ):
            return None
        sites.append(p)
    return sites


def _clauses(links: list[Link]) -> tuple[list[int], list[list[Triplet]]]:
    """Finite search over every label with unit propagation."""
    edges: list[list[Triplet]] = [[] for _ in range(N)]
    initial = [(1 << SIZE) - 1] * N
    for i, a, j, b, m in links:
        _need(
            ok=i in range(N)
            and 0 <= j < N + 3
            and a in range(SIZE)
            and b in range(SIZE),
        )
        _need(ok=_label(m, b) == a)
        if j >= N:
            _need(ok=j - N == (0, 1, 1, 2, 2, 2)[a])
            initial[i] &= ~(1 << a)
        elif i == j:
            _need(ok=a == b)
            initial[i] &= ~(1 << a)
        else:
            edges[i].append((a, j, b))
            edges[j].append((b, i, a))
    return initial, edges


def _sat(links: list[Link]) -> tuple[bool, int]:
    initial, edges = _clauses(links)
    stack = [initial]
    nodes = 0
    while stack:
        state = stack.pop()
        nodes += 1
        queue = [i for i in range(N) if state[i].bit_count() == 1]
        while queue:
            i = queue.pop()
            for a, j, b in edges[i]:
                if state[i] != (1 << a) or not state[j] & (1 << b):
                    continue
                state[j] &= ~(1 << b)
                if state[j].bit_count() == 1:
                    queue.append(j)
        if min(state) == 0:
            continue
        choices = [i for i in range(N) if state[i].bit_count() > 1]
        if not choices:
            return True, nodes
        j = min(choices, key=lambda k: (state[k].bit_count(), -len(edges[k])))
        for t in range(SIZE):
            if state[j] & (1 << t):
                new = state.copy()
                new[j] = 1 << t
                stack.append(new)
    return False, nodes


def _ok(sites: Data, pairs: set[Triplet], r: Iv, bound: int) -> bool:
    x = _sites(sites, r)
    if x is None:
        return False
    for i, j, m in pairs:
        y = _act(m, x[j])
        dot = sum((a * b for a, b in zip(x[i], y, strict=True)), _int(0))
        if (_int(2) * r * (_int(1) - dot)).lo * S <= bound * bound:
            return False
    return True


def _read(name: str) -> Data:
    return tuple(
        tuple(map(int, line.split())) for line in Path(name).read_text().splitlines()
    )


def _links() -> list[Link]:
    return [(i, a, j, b, h) for i, a, j, b, h in _read("cedges.dat")]


def _proof(data: Data, links: list[Link], r: Iv, goal: int) -> int:
    _need(ok=len(data) == N and 0 < r.lo <= r.h <= TOP)
    for i, _, j, _, _ in links:
        if j >= N:
            _need(ok=data[i][0] == j - N)
            if data[i][1] != j - N:
                _need(ok=2 * r.lo * (S + 1000 * data[i][2]) > goal**2)
    pairs = {(i, j, h) for i, _, j, _, h in links if j < N}
    todo = [r]
    count = 0
    while todo:
        seg = todo.pop()
        if _ok(data, pairs, seg, goal):
            count += 1
            _need(ok=count <= MAX)
        else:
            _need(ok=seg.h - seg.lo > MIN_STEP)
            k = (seg.h + seg.lo) // 2
            todo.extend((Iv(seg.lo, k), Iv(k, seg.h)))
    return count


def _knots() -> list[tuple[int, Data]]:
    raw = _read("points19.dat")
    return [
        (raw[j][0] * 10**7, raw[j + 1 : j + 1 + N]) for j in range(0, len(raw), N + 1)
    ]


def certificate() -> None:
    """Require the clause and geometry checks on the full radius band."""
    edges = _links()
    sat, nodes = _sat(edges)
    _need(ok=not sat)
    stdout.write(f"UNSAT in {nodes} nodes; {len(edges)} clauses\n")
    knots = _knots()
    _need(
        ok=knots[0][0] == 295 * S // 1000
        and any(lo == 3012 * S // 10000 for lo, _ in knots),
    )
    leaves = 0
    for i, (lo, data) in enumerate(knots):
        hi = knots[i + 1][0] if i + 1 < len(knots) else TOP
        target = S if lo >= 3012 * S // 10000 else 99 * S // 100
        count = _proof(data, edges, Iv(lo, hi), target)
        leaves += count
        stdout.write(f"{lo}..{hi}: {count}\n")
    stdout.write(f"total leaves={leaves}\n")


if __name__ == "__main__":
    certificate()
