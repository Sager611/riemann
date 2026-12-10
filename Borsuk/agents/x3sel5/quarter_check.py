"""Exact comparison certificate for a quarter fan and two equilateral fans."""

# /// script
# dependencies = ["python-sat"]
# ///
# ruff: noqa: PLR2004
from argparse import ArgumentParser
from functools import lru_cache
from itertools import combinations, permutations, product
from pathlib import Path
from sys import stdout

from forced_pole import SCALE, Problem
from gap_caps import ALL, excludes
from pysat.solvers import Glucose4

type Edge = tuple[int, int]
type Caps = tuple[int, int, int]
RAYS = (
    (0, 0),
    (0, 90),
    (0, 180),
    (0, 270),
    (1, 0),
    (1, 120),
    (1, 240),
    (2, 0),
    (2, 120),
    (2, 240),
)
OWN = (0, 0, 0, 0, 1, 1, 1, 2, 2, 2)
EDGES = tuple((i, j) for i, j in combinations(range(len(RAYS)), 2) if OWN[i] != OWN[j])
PAIR = {(i, j): OWN[i] + OWN[j] - 1 for i, j in EDGES}


def _short(x: int, y: int, turn: int) -> int:
    return abs((x - y + turn // 2) % turn - turn // 2)


def _menus() -> tuple[tuple[int, ...], ...]:
    angles = (0, 90, 180, 270)
    shape = {
        tuple(p[(v - s) % 360 // 120] for v in angles)
        for p in permutations((0, 3, 4))
        for s in angles
    }
    return tuple(
        a + b + c
        for a, b, c in product(
            sorted(p for p in shape if p.index(3) < p.index(4)),
            permutations((1, 3, 4)),
            permutations((2, 3, 4)),
        )
    )


def _wide(i: int, j: int) -> bool:
    return _short(RAYS[i][1], RAYS[j][1], 360) >= 120


class Quarter(Problem):
    """Independent phases with closed minor-angle comparisons."""

    @lru_cache(maxsize=12000)  # noqa: B019
    def arc(self, e: Edge, lo: int, hi: int) -> int:
        """Test a translated directed bearing difference against [lo,hi]."""
        (i, a), (j, b) = (RAYS[k] for k in e)
        f = self.fresh()
        tests = tuple(
            self.both(self.le(j, i, w + hi + a - b), self.le(i, j, -w - lo + b - a))
            for w in (-360, 0, 360)
        )
        for t in tests:
            self.add(f, -t)
        self.add(-f, *tests)
        return f

    def within(self, e: Edge, d: int) -> int:
        """Minor angle at most d."""
        return self.arc(e, -d, d)

    def beyond(self, e: Edge, d: int) -> int:
        """Minor angle at least d."""
        return self.arc(e, d, 360 - d)


def _build(*, mutate: bool) -> tuple[Quarter, dict[Edge, int]]:  # noqa: C901, PLR0912
    q = Quarter()
    for i in (1, 2):
        q.add(q.le(i, 0, 60))
        q.add(-q.le(i, 0, -61))  # exclude signed minimum before using negation
        q.add(q.le(0, i, 60))
    ev = {e: q.fresh() for e in EDGES}
    menus = _menus()
    if len(menus) != 432 or any(len(row) != len(RAYS) for row in menus):
        msg = "incomplete direct fan menu"
        raise ValueError(msg)
    if mutate:
        for lit in ev.values():
            q.add(-lit)
    else:
        for row in menus:
            q.add(*(lit for (i, j), lit in ev.items() if row[i] == row[j]))
    near = {e: q.both(lit, q.within(e, 59)) for e, lit in ev.items()}
    risk = q.fresh()
    for lit in near.values():
        q.add(-lit, risk)
    q.add(-risk, *near.values())
    for e, lit in ev.items():
        q.add(-lit, -q.within(e, 35))
    for f, g in combinations(EDGES, 2):
        i, j = f
        k, m = g
        if PAIR[f] != PAIR[g]:
            q.add(-near[f], -near[g])
            continue
        if i == k or j == m:
            continue
        if _wide(i, k) and _wide(j, m):
            q.add(-near[f], -near[g])
        for e in ((i, m), (k, j)):
            q.add(-near[f], -ev[g], -q.within(g, 89), -q.beyond(e, 151))
            q.add(-near[g], -ev[f], -q.within(f, 89), -q.beyond(e, 151))
            q.add(-ev[f], -ev[g], -q.within(f, 71), -q.within(g, 71), -q.beyond(e, 169))
            q.add(
                -risk,
                -ev[f],
                -ev[g],
                -q.within(f, 74),
                -q.within(g, 74),
                -q.beyond(e, 166),
            )
    return q, ev


def _learn(q: Quarter, ev: dict[Edge, int], caps: Caps) -> None:
    lits: list[int] = []
    for p, d in enumerate(caps):
        if d == ALL:
            continue
        choices = [q.both(lit, q.within(e, d)) for e, lit in ev.items() if PAIR[e] == p]
        v = q.fresh()
        q.add(-v, *choices)
        for j in choices:
            q.add(v, -j)
        lits.append(-v)
    q.add(*lits)


def _excluded(caps: tuple[int, ...]) -> bool:
    return excludes(tuple(a + 1 if a < 90 else ALL for a in caps))


def _widen(caps: list[int]) -> Caps:
    for j in range(3):
        lo, hi = caps[j], 91 if caps[j] != ALL else ALL
        while lo < hi:
            m = (lo + hi + 1) // 2
            if _excluded((*caps[:j], ALL if m == 91 else m, *caps[j + 1 :])):
                lo = m
            else:
                hi = m - 1
        caps[j] = ALL if lo == 91 else lo
    return caps[0], caps[1], caps[2]


def _verify(q: Quarter, ev: dict[Edge, int], *, mutate: bool) -> None:  # noqa: C901
    cuts: set[Caps] = set()
    with Glucose4(bootstrap_with=q.cnf) as s:
        for _ in range(64):
            if not s.solve():
                stdout.write(
                    f"Comparison UNSAT: {len(cuts)} verified gap cuts, "
                    f"{q.nvars} vars, {len(q.cnf)} clauses.\n",
                )
                return
            if mutate:
                msg = "control: the geometry alone has a surviving menu"
                raise ValueError(msg)
            model = s.get_model()
            if model is None:
                msg = "missing model"
                raise ValueError(msg)
            ph = q.coordinates(set(model))
            rays = tuple(ph[i] + SCALE * a for i, a in RAYS)
            used = [e for e, k in ev.items() if model[k - 1] == k]
            caps = [ALL, ALL, ALL]
            for i, j in used:
                d = (_short(rays[i], rays[j], 360 * SCALE) + SCALE - 1) // SCALE
                if d < 90:
                    p = PAIR[(i, j)]
                    caps[p] = min(caps[p], d)
            if not _excluded(tuple(caps)):
                msg = f"unresolved phases {ph[1:3]}/{SCALE}, edges {used}, caps {caps}"
                raise ValueError(msg)
            related = set(permutations(_widen(caps))) - cuts
            if not related:
                msg = "nonprogressing exclusion"
                raise ValueError(msg)
            start = len(q.cnf)
            for row in sorted(related):
                _learn(q, ev, row)
                cuts.add(row)
            for clause in q.cnf[start:]:
                s.add_clause(clause)
    msg = f"undecided at cut limit ({len(cuts)} verified cuts)"
    raise ValueError(msg)


def main() -> None:
    """Emit a propositional instance only after exact UNSAT."""
    p = ArgumentParser(description=__doc__)
    p.add_argument("--mutate", action="store_true")
    p.add_argument("--cnf", type=Path)
    args = p.parse_args()
    q, ev = _build(mutate=args.mutate)
    _verify(q, ev, mutate=args.mutate)
    if args.cnf is not None:
        with args.cnf.open("w") as f:
            f.write(f"p cnf {q.nvars} {len(q.cnf)}\n")
            for clause in q.cnf:
                f.write(" ".join(map(str, clause)) + " 0\n")


if __name__ == "__main__":
    main()
