"""Fail-closed integer replay of typed cap-cut separation on one assignment."""

# ruff: noqa: INP001
import argparse
import ctypes as ct
import json
import sys
from fractions import Fraction
from itertools import combinations
from math import isfinite, isqrt, sqrt
from pathlib import Path
from typing import Final, NoReturn

import numpy as np
from cut_family import ALL, FIVE, SCOPES, N, in_scope, private_bits

ROOT: Final = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parent / "n7M"))
sys.path.insert(0, str(ROOT.parent / "n7ineq"))
from check_restricted import Ray, dot, load, neg, solve  # noqa: E402
from verify_strong import cuts  # noqa: E402

SCALE: Final = 1 << 30
NORM: Final = 1 << 32
MASS: Final = 1 << 22
BUDGET: Final = 450_000
THREE: Final = 3
CAPS: Final = 238
BOOL: Final = 126
SELECTED: Final = 451
EXTRAS: Final = 4
LIFT_BYTES: Final = 70_000


def below(d: int, norms: int, b: Fraction) -> bool:
    """Exactly decide d/sqrt(norms) <= b, including negative bounds."""
    if d < 0 <= b:
        return True
    if b < 0 <= d:
        return False
    x = (d * b.denominator) ** 2
    y = b.numerator ** 2 * norms
    return x >= y if b < 0 else x <= y


def upper_gram(rs: list[Ray], ds: list[int]) -> list[list[int]]:
    """Entrywise dyadic upper bounds on the true unit Gram matrix."""
    den = [isqrt(n * NORM**2) for n in ds]
    rows: list[list[int]] = []
    for a, la in zip(rs, den, strict=True):
        row: list[int] = []
        for b, lb in zip(rs, den, strict=True):
            d = dot(a, b)
            p = la * lb if d >= 0 else (la + 1) * (lb + 1)
            row.append(-((-SCALE * NORM**2 * d) // p))
        rows.append(row)
    return rows


def append_lift(rows: list[tuple[Ray, int]], path: Path | None) -> list[Ray]:
    """Read exactly four extra coordinates on each free Boolean antipodal pair."""
    if path is None:
        return [neg(r) for r, _ in rows]
    if path.stat().st_size > LIFT_BYTES:
        sys.exit("lift table too large")
    raw = json.loads(path.read_text(encoding="utf-8"))
    mask = {str(m) for _, m in rows[2*N:BOOL:2]}
    if type(raw) is not dict or set(raw) != mask:
        sys.exit("wrong lift inventory")
    lifts: dict[int, Ray] = {}
    for m, v in raw.items():
        if (type(v) is not list or len(v) != EXTRAS
                or any(type(x) is not int or abs(x) >= 10**10 for x in v)):
            sys.exit("invalid lift row")
        lifts[int(m)] = tuple(v)
    return [neg((*r, *(lifts.get(m) or neg(lifts.get(m ^ ALL, (0,) * EXTRAS)))))
            if 2*N <= j < BOOL else neg((*r, *((0,) * EXTRAS)))
            for j, (r, m) in enumerate(rows)]


class Replay:
    """Geometry predicates and the sorted minimal-cut DFS."""

    def __init__(
        self, path: Path, c: Fraction, scope: str, *, lift: Path | None = None,
    ) -> None:
        """Read and validate assignments, all pair constraints and setup."""
        rows = load(path, {2, 3, 4, 5}, {2, 3})
        if len(rows) != CAPS:
            sys.exit("bad inventory")
        self.masks = [m for _, m in rows]
        self.keys = [("z" if j < BOOL else "w", m)
                     for j, m in enumerate(self.masks)]
        self.rays = append_lift(rows, lift)
        self.dim = N - 1 + (0 if lift is None else EXTRAS)
        self.norms = [dot(r, r) for r in self.rays]
        dependence = solve(
            [[Fraction(self.rays[j][i]) for j in range(N - 1)] for i in range(N - 1)],
            [Fraction(-self.rays[N - 1][i]) for i in range(N - 1)],
        )
        if dependence is None or min(dependence) <= 0:
            sys.exit("six-face duplicates need positive axis dependence")
        self.neigh: list[set[int]] = [set() for _ in rows]
        self.limit, self.t = c**2, c
        self.scope = scope
        self.max_size = FIVE if scope in {"core", "five"} else N
        ang = 2 * self.limit - 1
        for j, k in combinations(range(CAPS), 2):
            d, ns = dot(self.rays[j], self.rays[k]), self.norms[j] * self.norms[k]
            a, b = self.masks[j], self.masks[k]
            pair = self.keys[j], self.keys[k]
            if a & b and not below(-d, ns, c):
                sys.exit(f"shared-label pair failure: {pair}")
            if not below(d, ns, ang):
                if a | b == ALL:
                    sys.exit(f"forbidden pair overlap: {pair}")
                self.neigh[j].add(k)
        self.g = upper_gram(self.rays, self.norms)
        self.fg = np.ascontiguousarray(np.array(self.g, dtype=np.float64) / SCALE)
        self.arg = np.full((1, N), -1, dtype=np.int32)
        self.ds = np.empty(1, dtype=np.float64)
        self.ws = np.empty((1, N), dtype=np.float64)
        lib = ct.CDLL(str(ROOT / "scan.dylib"))
        self.project = lib.project
        doub = np.ctypeslib.ndpointer(dtype=np.float64, flags="C_CONTIGUOUS")
        ints = np.ctypeslib.ndpointer(dtype=np.int32, flags="C_CONTIGUOUS")
        self.project.argtypes = [ct.c_int, doub, ct.c_int, ints, doub, doub]
        self.project.restype = None
        self.prefixes = 0
        self.pruned = 0

    def propose(self, ids: tuple[int, ...]) -> tuple[int, ...]:
        """Get candidate weights. No floating-point output is trusted."""
        self.arg.fill(-1)
        self.arg[0, :len(ids)] = ids
        self.project(CAPS, self.fg, 1, self.arg, self.ds, self.ws)
        rates = tuple(float(x) for x in self.ws[0, :len(ids)])
        if not isfinite(float(self.ds[0])) or not all(isfinite(x) for x in rates):
            return ()
        return tuple(max(0, round(MASS * x)) for x in rates)

    def cheap_bound(self, ids: tuple[int, ...], ws: tuple[int, ...]) -> bool:
        """Certify a nonnegative nonzero weighted combination within tB."""
        mass = sum(ws)
        if mass <= 0 or len(ids) != len(ws) or any(w < 0 for w in ws):
            return False
        num = 0
        for a, i in enumerate(ids):
            w = ws[a]
            num += w*w*self.g[i][i]
            num += 2*w*sum(ws[b]*self.g[i][ids[b]] for b in range(a))
        return num * self.limit.denominator <= SCALE * mass**2 * self.limit.numerator

    def prune(self, ids: tuple[int, ...]) -> bool:
        """Verify the uniform or proposed convex combination, or keep branch."""
        return self.cheap_bound(ids, (1,) * len(ids)) or self.cheap_bound(
            ids, self.propose(ids),
        )

    def failure(self, ids: tuple[int, ...]) -> NoReturn:
        """Reject an unpruned full cut, reporting an exact hit if found."""
        w = self.propose(ids)
        if len(ids) != len(w):
            sys.exit(f"unverified cut: {[self.keys[j] for j in ids]}")
        data = [self.rays[j] for j in ids]
        scales = [a / sqrt(self.norms[j]) for j, a in zip(ids, w, strict=True)]
        coords = [round(sum(x * r[i] for x, r in zip(scales, data, strict=True)))
                  for i in range(self.dim + 1)]
        coords[N - 1] = -sum(coords[:N - 1])
        q = tuple(coords)
        hit = any(q) and all(
            not below(dot(q, self.rays[j]), dot(q, q) * self.norms[j], self.t)
            for j in ids
        )
        title = "certified common hit" if hit else "unverified cut"
        sys.exit(f"{title}: {[self.keys[j] for j in ids]}, Q={q}")

    def extendible(self, ids: tuple[int, ...], *, full: bool) -> bool:
        """Prune redundant, out-of-scope or certified-empty branches."""
        masks = [self.masks[k] for k in ids]
        private = private_bits(masks)
        if not all(m & private for m in masks):
            return False
        self.prefixes += 1
        if self.prefixes >= BUDGET:
            sys.exit("prefix budget exhausted; no certificate")
        if full and not in_scope(
            masks, private.bit_count(),
            mixed=ids[0] < BOOL <= ids[-1], scope=self.scope,
        ):
            return False
        if len(ids) >= THREE and self.prune(ids):
            self.pruned += 1
            return False
        if full:
            self.unresolved(ids)
            return False
        return len(ids) < self.max_size

    def unresolved(self, ids: tuple[int, ...]) -> None:
        """Reject an unverified full cut in normal replay."""
        self.failure(ids)

    def check_dfs(self, face: tuple[int, ...], union: int, next_ids: set[int]) -> None:
        """Sort by cap index, preserving every minimal forbidden full union."""
        possible = union
        for j in next_ids:
            possible |= self.masks[j]
        if possible != ALL:
            return
        for j in sorted(next_ids):
            merged = union | self.masks[j]
            ids = (*face, j)
            if merged != union and self.extendible(ids, full=merged == ALL):
                self.check_dfs(ids, merged, next_ids & self.neigh[j])

    def verify_selected(self) -> None:
        """Verify the inherited 451 individually."""
        key = {k: i for i, k in enumerate(self.keys)}
        selected = cuts()
        unique = {frozenset(c) for c in selected}
        if len(selected) != SELECTED or len(unique) != SELECTED:
            sys.exit("wrong inherited cut inventory")
        for cut in selected:
            ids = tuple(sorted(key[k] for k in cut))
            if not self.prune(ids):
                self.failure(ids)

    def verify(self) -> None:
        """Fail closed on any in-scope unverified cut."""
        self.verify_selected()
        self.check_dfs((), 0, set(range(CAPS)))
        scope = self.scope if self.dim == N - 1 else f"{self.scope}, dim {self.dim}"
        sys.stdout.write(f"{scope} PASS at {self.t}: {self.prefixes} prefixes, "
                         f"{self.pruned} hull prunes; all pairs + 451 inherited cuts\n")


def main() -> None:
    """Run a particular exact replay. No search timeout is a pass."""
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("path", type=Path)
    cli.add_argument("--c", type=Fraction, default=Fraction(433, 625))
    cli.add_argument("--scope", choices=SCOPES, default="full")
    cli.add_argument("--lift", type=Path)
    args = cli.parse_args()
    if not 0 < args.c < 1:
        sys.exit("need 0<c<1")
    Replay(args.path, args.c, args.scope, lift=args.lift).verify()


if __name__ == "__main__":
    main()
