#!/usr/bin/env python3
"""Adapted from borsukcell5 samples.py and solve.py for 5D and six colours."""

from itertools import combinations
from pathlib import Path
from sys import argv, stdin, stdout
from typing import TYPE_CHECKING

import numpy as np
from numpy.typing import NDArray

if TYPE_CHECKING:
    from types import TracebackType
    from typing import Self

    class _Cadical:
        """Used portion of python-sat's untyped interface."""

        def __enter__(self) -> Self:
            """Allocate solver."""
            ...

        def __exit__(
            self,
            typ: type[BaseException] | None,
            err: BaseException | None,
            tb: TracebackType | None,
        ) -> None:
            """Free solver."""
            ...

        def add_clause(self, c: list[int]) -> None: ...
        def solve_limited(self) -> bool | None: ...
        def get_model(self) -> list[int]: ...
        def accum_stats(self) -> dict[str, int]: ...
        def conf_budget(self, n: int) -> None: ...
else:
    from pysat.solvers import Cadical153 as _Cadical

ROOT = Path(__file__).resolve().parent
A = NDArray[np.float64]
Grid = NDArray[np.int64]
SCALE = 10**7
COLOURS = 6
FOUR = 4
SWITCH = 0.37
INITIAL = 20
LARGE = 5000


def _sphere(rng: np.random.Generator, n: int) -> A:
    z = rng.normal(size=(n, 5))
    return z / np.linalg.norm(z, axis=1)[:, None]


def _support(r: float, p: A, d: A) -> A:
    """Expose the lens in every direction by enumerating active spheres."""
    c = np.vstack((np.zeros(5), p))
    s = np.array([r] + [1.0] * len(p))
    ans = np.zeros_like(d)
    best = np.zeros(len(d))
    for k in range(1, 6):
        for subset in combinations(range(len(c)), k):
            i = subset[0]
            m = c[list(subset[1:])] - c[i]
            w = ((m * m).sum(1) + s[i] - s[list(subset[1:])]) / 2
            x = np.linalg.lstsq(m, w, rcond=None)[0] if k > 1 else np.zeros(5)
            if x @ x > s[i] + 1e-10:
                continue
            v = d - (d @ m.T) @ np.linalg.pinv(m.T) if k > 1 else d
            a = (
                c[i]
                + v
                * (
                    np.sqrt(max(0.0, s[i] - x @ x))
                    / np.maximum(np.linalg.norm(v, axis=1), 1e-14)
                )[:, None]
                + x
            )
            y = (d * a).sum(1)
            valid = (y > best) & (
                (a * a).sum(1)[:, None] - 2 * a @ c.T + np.sum(c * c, axis=1)
                <= s + 1e-9
            ).all(axis=1)
            best[valid] = y[valid]
            ans[valid] = a[valid]
    if min(best) <= 0:
        raise ArithmeticError
    return ans


def _sites(m: int, r: float, n: int) -> Grid:
    if m == 0:
        t = 2 * np.pi * np.arange(n) / n
        return np.rint(
            SCALE * np.column_stack((np.cos(t), np.sin(t), np.zeros((n, 3)))),
        ).astype(np.int64)
    gram = (np.eye(m) - 1 / m) * r * m / (m - 1)
    p = np.zeros((m, 5))
    p[:, : m - 1] = np.linalg.qr(gram)[0][:, : m - 1] * np.sqrt(r * m / (m - 1))
    rng = np.random.default_rng(815)
    d = _sphere(rng, n)
    e = (d @ p.T).min(axis=1)
    rays = d * np.minimum(np.sqrt(r), e + np.sqrt(e**2 + 1 - r))[:, None]
    surface = _support(r, p, _sphere(rng, 3 * n // 4))
    cand = np.vstack((p, surface, rays))
    key = np.rint(2000 * cand).astype(int)
    idx = np.sort(np.unique(key, axis=0, return_index=True)[1])[:n]
    q = np.rint(SCALE * (1 - 2e-6) * cand[idx]).astype(np.int64)
    b = q / SCALE
    if (
        len(b) != n
        or np.max(np.sum(b * b, axis=1)) > r
        or np.max(np.linalg.norm(b[:, None] - p, axis=2)) > 1
    ):
        raise ValueError
    return q


def _local(p: Grid) -> tuple[int, str]:
    if argv[-1] == "emit":
        stdout.write(f"{len(p)} 6000 5\n")
        np.savetxt(stdout, p, fmt="%d")
        raise SystemExit
    z, c = stdin.read().split()
    if len(c) != len(p) or set(c) - set("012345"):
        raise ValueError
    return int(z), c


def _distances(p: Grid) -> Grid:
    z = (p * p).sum(1)
    matrix: Grid = z[:, None] + z - 2 * (p @ p.T)
    return matrix


def _graph(d: Grid, t: int) -> list[int]:
    m = np.packbits(d > (t * 10000) ** 2, axis=1, bitorder="little")
    return [int.from_bytes(r, "little") for r in m]


def _separate(sol: _Cadical, a: int, b: int) -> None:
    for c in range(COLOURS):
        sol.add_clause([-a - c, -b - c])


def _join(
    d: Grid,
    g: list[int],
    ind: dict[int, int],
    sol: _Cadical,
    cap: int,
) -> int:
    keep = list(ind)
    k = len(keep)
    # Every internal variable means a colour occurs below it.
    # Only the implications from child to parent are necessary.
    children: dict[int, tuple[int, int]] = {}
    members: dict[int, int] = {}
    common: dict[int, int] = {}
    union: dict[int, int] = {}

    def tree(ids: list[int]) -> int:
        if len(ids) == 1:
            i = ids[0]
            x = ind[i]
            members[x] = 1 << i
            common[x] = union[x] = g[i]
            return x
        u = max(ids, key=lambda i: d[i, ids[0]])
        v = max(ids, key=lambda i: d[i, u])
        ids.sort(key=lambda i: d[i, u] - d[i, v])
        h = len(ids) // 2
        left, right = tree(ids[:h]), tree(ids[h:])
        x = 6 * (k + len(children)) + 1
        children[x] = (left, right)
        members[x] = members[left] | members[right]
        common[x] = common[left] & common[right]
        union[x] = union[left] | union[right]
        for a in range(6):
            sol.add_clause([-left - a, x + a])
            sol.add_clause([-right - a, x + a])
        return x

    edges = 0

    def encode(a: int, b: int) -> None:
        nonlocal edges
        if edges > cap or union[a] & members[b] == 0:
            return
        if common[a] & members[b] == members[b]:
            edges += 1
            _separate(sol, a, b)
            return
        if a == b:
            lft, rgt = children[a]
            encode(lft, lft)
            encode(rgt, rgt)
            encode(lft, rgt)
            return
        if members[a].bit_count() < members[b].bit_count():
            a, b = b, a
        for y in children[a]:
            encode(y, b)

    root = tree(keep[:])
    encode(root, root)
    return edges


def _shrink(g: list[int]) -> tuple[list[int], list[int]]:
    n = len(g)
    order = sorted(range(n), key=lambda i: -g[i].bit_count())
    keep: list[int] = []
    for i in order:
        if g[i] and not any(g[i] & g[j] == g[i] for j in keep):
            keep.append(i)
    # A vertex without private neighbours can reuse its dominator's colour.
    clique: list[int] = []
    for i in keep:
        if all(g[i] >> j & 1 for j in clique):
            clique.append(i)
    keep = clique + [i for i in keep if i not in clique]
    return keep, clique


def _colorable(
    d: Grid,
    t: int,
    limit: int = 3000,
    witness: list[int] | None = None,
    cap: int = 95000,
) -> tuple[str, int, int, int]:
    g = _graph(d, t)
    n = len(g)
    keep, clique = _shrink(g)
    if len(clique) > COLOURS:
        return "U", len(keep), 0, 0
    k = len(keep)
    ind = {j: i * 6 + 1 for i, j in enumerate(keep)}
    with _Cadical() as sol:
        for i, j in enumerate(keep):
            x = ind[j]
            sol.add_clause(list(range(x, x + min(i + 1, 6))))
            if i < len(clique):
                sol.add_clause([x + i])
        edges = _join(d, g, ind, sol, cap)
        sol.conf_budget(limit)
        val = sol.solve_limited()
        if val is True and edges > cap:
            val = None
        if val is True and witness is not None:
            pos = {u for u in sol.get_model() if u > 0}
            labels = {j: next(k for k in range(6) if ind[j] + k in pos) for j in keep}
            for i in range(n):
                if i not in labels:
                    labels[i] = (
                        labels[next(j for j in keep if g[i] & g[j] == g[i])]
                        if g[i]
                        else 0
                    )
                witness.append(labels[i])
        return (
            ("?" if val is None else "S" if val else "U"),
            k,
            edges,
            sol.accum_stats()["conflicts"],
        )


def _run(m: int, r: float, n: int) -> None:
    q = _sites(m, r, n)
    hi, label = _local(q)
    d = _distances(q)
    vals = np.array(list(map(int, label)))
    maxsq = max(d[vals == j][:, vals == j].max(initial=0) for j in range(6))
    if maxsq > (10000 * hi) ** 2:
        raise ArithmeticError
    cap = 125000 if (m, r) < (FOUR, SWITCH) else 95000
    floor = 750
    low, best = floor, hi
    logs = []
    for step in (20, 10, 5):
        val = low + step if step < INITIAL else best - 10
        while low < val < best:
            witness: list[int] = []
            status, _, edges, _ = _colorable(d, val, 5000, witness, cap)
            if status == "?" and edges > cap:
                mini = _colorable(d[:1050, :1050], val, 5000)
                if mini[0] == "U":
                    status = "U"
            logs.append(f"{val}{status}:{edges}")
            if status == "U":
                low = val
                break
            if status == "S":
                best = val
                vals = np.array(witness)
                if (
                    max(d[vals == j][:, vals == j].max(initial=0) for j in range(6))
                    > (10000 * best) ** 2
                ):
                    raise ArithmeticError
            val -= step
    proof = str(low) if low > floor else "?"
    stdout.write(
        f"{m} {r:.6f} {n} local={hi} exact={proof}..{best} " + " ".join(logs) + "\n",
    )
    stdout.flush()
    (ROOT / f"labels-{m}-{r:.6f}").write_text(label)


def _dense(m: int, r: float) -> None:
    small = _sites(m, r, 1500)
    label = (ROOT / f"labels-{m}-{r:.6f}").read_text()
    chosen = _sites(m, r, 6000)
    # First occurrence order preserves small and samples fresh contacts independently.
    all_points = np.vstack((small, chosen))
    _, idx = np.unique(all_points, axis=0, return_index=True)
    order = np.sort(idx)
    if len(order) < LARGE:
        raise ArithmeticError
    seed = np.random.default_rng(815).permutation(order[1500:])[:3500]
    p = np.vstack((small, all_points[seed]))
    hi, found = _local(p)
    vals = np.array(list(map(int, found)))
    if (
        max(_distances(p[vals == j]).max(initial=0) for j in range(6))
        > (10000 * hi) ** 2
    ):
        raise ArithmeticError
    stdout.write(f"{m} {r:.6f} local5000={hi} seeds={found[:m]}/{label[:m]}")
    if m == COLOURS and len(set(found[:6])) == COLOURS:
        contacts = p[:6]
        cosine = p @ contacts.T
        rank = np.argsort(np.argsort(-cosine, axis=1), axis=1)
        ix = np.array([found[:6].index(c) for c in found])
        count = np.bincount(rank[np.arange(len(p)), ix], minlength=6)
        stdout.write(" rank=" + str(count.tolist()))
    stdout.write("\n")
    stdout.flush()


if __name__ == "__main__":
    mm, rr = int(argv[1]), float(argv[2])
    if mm == 0:
        _run(0, 0, int(rr))
    elif "dense" in argv:
        _dense(mm, rr)
    else:
        _run(mm, rr, 1500)
