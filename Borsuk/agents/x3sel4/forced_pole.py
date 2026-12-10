"""Exhaust exact angular difference constraints for the hard-hard risky case."""

# ruff: noqa: INP001
from argparse import ArgumentParser
from itertools import combinations, permutations, product
from pathlib import Path
from sys import stdout

from gap_caps import ALL, CAPS, FALLBACK, excludes, verify
from mixed_check import Edge
from pysat.solvers import Glucose4
from strong_turn_check import verify as verify_turn

type Bearing = tuple[int, int]  # real variable index and fixed degree shift
type Bound = tuple[int, int, int]  # x_i - x_j <= k, integer degrees
SCALE = 5  # anchor, phase d, pole x, leaves y,z
WIDTH = 12
SIGN = 1 << (WIDTH - 1)
BEARINGS: tuple[Bearing, ...] = (
    (0, 0),
    (0, 120),
    (0, 240),
    (1, 0),
    (1, 120),
    (1, 240),
    (2, 0),
    (3, 0),
    (4, 0),
)
N0 = (0, 3)
M0 = (1, 3)
SAFE = {(1, 4), (2, 5), (2, 4), (0, 5)}
PERMS = tuple(tuple(permutations((i, 3, 4))) for i in range(2))
RANGES = ((36, 60), (-24, 120), (96, 360), (96, 360))
CUT_LIMIT = 64
NEAR, MODERATE, TURN = 60, 90, 360
SOFT_OWNER = 2


class Problem:
    """Boolean implications plus exact difference atoms."""

    def __init__(self) -> None:
        """Allocate fixed anchor and signed bearing variables."""
        self.cnf: list[tuple[int, ...]] = []
        self.nvars = 0
        self.atoms: dict[Bound, int] = {}
        self.angles: dict[tuple[Edge, int], int] = {}
        self.true = self.fresh()
        self.add(self.true)
        self.bits = (
            (-self.true,) * WIDTH,
            *(tuple(self.fresh() for _ in range(WIDTH)) for _ in RANGES),
        )
        self.diffs: dict[tuple[int, int], tuple[int, ...]] = {}

    def add(self, *clause: int) -> None:
        """Append a CNF clause."""
        self.cnf.append(clause)

    def fresh(self) -> int:
        """Allocate a fresh variable."""
        self.nvars += 1
        return self.nvars

    def both(self, a: int, b: int) -> int:
        """Return a literal equivalent to the conjunction."""
        if b in (a, self.true):
            return a
        if a == self.true:
            return b
        if a == -b or -self.true in (a, b):
            return -self.true
        out = self.fresh()
        self.add(-out, a)
        self.add(-out, b)
        self.add(out, -a, -b)
        return out

    def xor(self, a: int, b: int) -> int:
        """Return a literal equivalent to exclusive or."""
        if b == -self.true:
            return a
        if b == self.true:
            return -a
        if a == -self.true:
            return b
        if a == self.true:
            return -b
        out = self.fresh()
        self.add(-out, a, b)
        self.add(-out, -a, -b)
        self.add(out, -a, b)
        self.add(out, a, -b)
        return out

    def difference(self, i: int, j: int) -> tuple[int, ...]:
        """Return the low bits of x_i+not(x_j)+1."""
        if j == 0:
            return self.bits[i]
        key = (i, j)
        if key not in self.diffs:
            carry = self.true
            row = []
            for a, b in zip(self.bits[i], self.bits[j], strict=True):
                x = self.xor(a, -b)
                row.append(self.xor(x, carry))
                carry = -self.both(-self.both(a, -b), -self.both(x, carry))
            self.diffs[key] = tuple(row)
        return self.diffs[key]

    def le(self, i: int, j: int, k: int) -> int:
        """Return the literal x_i-x_j <= k degrees on the scaled lattice."""
        if i == j:
            return self.true if k >= 0 else -self.true
        bound = SCALE * k + SIGN
        if bound < 0:
            return -self.true
        if bound >= 2 * SIGN - 1:
            return self.true
        key = (i, j, k)
        if key not in self.atoms:
            *low, msb = self.difference(i, j)
            ok = self.true
            for p, w in enumerate((*low, -msb)):
                ok = -self.both(w, -ok) if bound & (1 << p) else self.both(-w, ok)
            self.atoms[key] = ok
        return self.atoms[key]

    def angle(self, e: Edge, limit: int) -> int:
        """Return the indicator of the smaller circular angle <= limit."""
        key = (e, limit)
        if key in self.angles:
            return self.angles[key]
        (i, a), (j, b) = (BEARINGS[k] for k in e)
        result = self.fresh()
        arr = []
        for turn in (-360, 0, 360):
            hi = self.le(j, i, turn + limit + a - b)
            lo = self.le(i, j, limit - turn + b - a)
            both = self.both(hi, lo)
            self.add(result, -both)
            arr.append(both)
        self.add(-result, *arr)
        self.angles[key] = result
        return result

    def coordinates(self, model: set[int]) -> tuple[int, ...]:
        """Decode fifth-degree coordinates."""
        return tuple(
            sum(1 << i for i, b in enumerate(row[:-1]) if b in model)
            - SIGN * (row[-1] in model)
            for row in self.bits
        )


def _away(e: Edge, dirs: tuple[int, ...]) -> tuple[int, int]:
    i, j = e
    a, b = dirs[i], dirs[j]
    return (a, -b) if (j // 3 - i // 3) % 3 == 1 else (-a, b)


def _gaps(q: Problem, edges: dict[Edge, int]) -> None:
    rows: list[list[tuple[int, int]]] = []
    for owner in ((0, 1), (0, 2), (1, 2)):
        row = [(FALLBACK, q.true)]
        for a, g in CAPS:
            if owner == (0, 1):
                if a <= NEAR:
                    row.append((g, q.le(1, 0, a)))
            elif a > NEAR:
                es = [
                    q.both(lit, q.angle(e, a))
                    for e, lit in edges.items()
                    if tuple(i // 3 for i in e) == owner
                ]
                indicator = q.fresh()
                for lit in es:
                    q.add(-lit, indicator)
                q.add(-indicator, *es)
                row.append((g, indicator))
        rows.append(row)
    for combo in product(*rows):
        if sum(g for g, _ in combo) <= TURN:  # all gap bounds are strict
            q.add(*(-lit for _, lit in combo))


def _build(*, mutate: bool) -> tuple[Problem, dict[Edge, int]]:
    q = Problem()
    # Absolute domain guards keep every signed difference in range.
    for i, (lo, hi) in enumerate(RANGES, 1):
        q.add(q.le(i, 0, hi))
        q.add(q.le(0, i, -lo))
    # d in (36,60], x in [d-60,60+d], x+120 <= y < z <= x+240, z-y <120.
    base = (
        q.le(1, 0, 60),
        -q.le(1, 0, 36),
        q.le(1, 2, 60),
        q.le(2, 1, 60),
        q.le(2, 3, -120),
        -q.le(4, 3, 0),
        q.le(4, 2, 240),
        -q.le(3, 4, -120),
    )
    for lit in base:
        q.add(lit)
    ids = {
        (i, j): q.fresh()
        for i, j in combinations(range(len(BEARINGS)), 2)
        if i // 3 != j // 3 and (i, j) not in SAFE
    }
    q.add(ids[N0])
    q.add(q.le(2, 0, 60), ids[M0])
    # Every one of these pure fans must be blocked, even after swapping reserves.
    soft = ((3, 2, 2), (2, 3, 3)) if mutate else ((3, 2, 2), (2, 3, 3), (2, 3, 4))
    for a, b, c in product(*PERMS, soft):
        row = a + b + c
        q.add(*(k for (i, j), k in ids.items() if row[i] == row[j]))
    for i, j, k in combinations(range(len(BEARINGS)), 3):
        tri = ((i, j), (i, k), (j, k))
        if all(e in ids for e in tri):
            q.add(*(-ids[e] for e in tri))
    dirs = tuple(q.fresh() for _ in BEARINGS)
    for e, lit in ids.items():
        u, v = _away(e, dirs)
        if e[1] // 3 == SOFT_OWNER:  # only the hard-hard pair may have a near edge
            q.add(-lit, -q.angle(e, 60))
        q.add(-lit, -q.angle(e, 122), u, v)
        turn = q.angle(e, 97)
        q.add(-lit, -turn, u)
        q.add(-lit, -turn, v)
    _gaps(q, ids)
    return q, ids


def _minima(bearings: tuple[int, ...], far: tuple[Edge, ...]) -> tuple[int, ...]:
    angle = [ALL] * 3
    for i, j in far:
        delta = (bearings[i] - bearings[j]) % (360 * SCALE)
        a = (min(delta, 360 * SCALE - delta) + SCALE - 1) // SCALE
        owner = i // 3 + j // 3 - 1
        if a <= MODERATE:
            angle[owner] = min(angle[owner], a)
    return tuple(angle)


def _widen(minima: tuple[int, ...]) -> tuple[int, ...]:
    result = list(minima)
    for i in (1, 2, 0):
        if result[i] == ALL:
            continue
        low, high = result[i], 60 if i == 0 else MODERATE + 1
        while low < high:
            mid = (low + high + 1) // 2
            result[i] = ALL if mid > MODERATE else mid
            if excludes(tuple(result)):
                low = mid
            else:
                high = mid - 1
        result[i] = ALL if low > MODERATE else low
    return tuple(result)


def _gap_cut(q: Problem, ids: dict[Edge, int], minima: tuple[int, ...]) -> None:
    deny = [-q.le(1, 0, minima[0])]
    for pair, a in enumerate(minima[1:], 2):
        if a == ALL:
            continue
        use = q.fresh()
        for e, k in ids.items():
            if sum(i // 3 for i in e) == pair:
                q.add(-k, -q.angle(e, a), use)
        deny.append(-use)
    q.add(*deny)


def _run(*, mutate: bool, cnf: Path | None) -> None:
    verify()
    verify_turn()
    q, ids = _build(mutate=mutate)
    cuts = 0
    with Glucose4(bootstrap_with=q.cnf) as sat:
        for _ in range(CUT_LIMIT):
            if not sat.solve():
                break
            model = sat.get_model()
            if model is None:
                msg = "missing Boolean model"
                raise ValueError(msg)
            s = set(model)
            values = q.coordinates(s)
            far = tuple(e for e, k in ids.items() if k in s)
            bearings = tuple(values[i] + a * SCALE for i, a in BEARINGS)
            minima = _minima(bearings, far)
            if not excludes(minima):
                split = (2, 3, 4)
                rows = (a + b + split for a, b in product(*PERMS))
                repair = next(
                    (p for p in rows if all(p[i] != p[j] for i, j in far)),
                    None,
                )
                msg = (
                    f"abstract survivor {values=} (fifth degrees), {far=}; "
                    f"{minima=}; {repair=}"
                )
                raise ValueError(msg)
            cuts += 1
            prev = len(q.cnf)
            _gap_cut(q, ids, _widen(minima))
            for clause in q.cnf[prev:]:
                sat.add_clause(clause)
        else:
            msg = "contact-gap cut budget exhausted"
            raise ValueError(msg)
    stdout.write(
        f"UNSAT: {cuts} gap cuts; {q.nvars} variables, {len(q.cnf)} clauses.\n",
    )
    if cnf is not None:
        cnf.write_text(
            f"p cnf {q.nvars} {len(q.cnf)}\n"
            + "".join(" ".join(map(str, c)) + " 0\n" for c in q.cnf),
            encoding="ascii",
        )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--mutate", action="store_true")
    parser.add_argument("--cnf", type=Path)
    args = parser.parse_args()
    _run(mutate=args.mutate, cnf=args.cnf)
