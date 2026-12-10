"""Exhaust exact angular difference constraints for the hard-hard risky case."""

# ruff: noqa: INP001
from argparse import ArgumentParser
from itertools import combinations, permutations, product
from pathlib import Path
from sys import stdout

from pysat.solvers import Glucose4

from mixed_check import Edge

type Bearing = tuple[int, int]  # real variable index and fixed degree shift
type Bound = tuple[int, int, int]  # x_i - x_j <= k, integer degrees
type Arc = tuple[int, int, int, int]  # origin, destination, weight, atom literal
NODES = 5  # anchor, phase d, pole x, leaves y,z
BEARINGS: tuple[Bearing, ...] = (
    (0,0), (0,120), (0,240), (1,0), (1,120), (1,240), (2,0), (3,0), (4,0),
)
N0 = (0,3)
M0 = (1,3)
SAFE = {(1,4), (2,5), (2,4), (0,5)}
PERMS = tuple(tuple(permutations((i,3,4))) for i in range(2))
WIDE = 120
MEM = 12_000


class Problem:
    """Boolean implications plus exact difference atoms."""

    def __init__(self) -> None:
        self.cnf: list[tuple[int, ...]] = []
        self.nvars = 0
        self.atoms: dict[Bound, int] = {}
        self.angles: dict[tuple[Edge, int], int] = {}
        self.true = self.fresh()
        self.add(self.true)

    def add(self, *clause: int) -> None:
        """Append a CNF clause."""
        self.cnf.append(clause)

    def fresh(self) -> int:
        """Allocate a fresh variable."""
        self.nvars += 1
        return self.nvars

    def le(self, i: int, j: int, k: int) -> int:
        """Return the literal x_i-x_j <= k."""
        if i == j:
            return self.true if k >= 0 else -self.true
        key = (i,j,k)
        if key not in self.atoms:
            self.atoms[key] = self.fresh()
        return self.atoms[key]

    def angle(self, e: Edge, limit: int) -> int:
        """Return the indicator of the smaller circular angle <= limit."""
        key = (e,limit)
        if key in self.angles:
            return self.angles[key]
        (i,a), (j,b) = (BEARINGS[k] for k in e)
        result = self.fresh()
        arr = []
        for turn in (-360,0,360):
            hi = self.le(j,i,turn+limit+a-b)
            lo = self.le(i,j,limit-turn+b-a)
            both = self.fresh()
            self.add(-both,hi)
            self.add(-both,lo)
            self.add(both,-hi,-lo)
            self.add(result,-both)
            arr.append(both)
        self.add(-result,*arr)
        self.angles[key] = result
        return result

    def theory(self, model: set[int]) -> tuple[tuple[int, ...] | None, tuple[int, ...]]:
        """Bellman-Ford; return a valid cut or an exact fifth-degree placement."""
        arcs: list[Arc] = []
        for (i,j,k), lit in self.atoms.items():
            arcs.append((j,i,NODES*k,lit) if lit in model else (i,j,-NODES*k-1,-lit))
        value = [0]*NODES
        back: list[Arc | None] = [None]*NODES
        for _ in range(NODES):
            changed = None
            for arc in arcs:
                i,j,w,_lit = arc
                if value[j] > value[i]+w:
                    value[j] = value[i]+w
                    back[j] = arc
                    changed = j
            if changed is None:
                return None, tuple(v-value[0] for v in value)
        if changed is None:
            msg = "no negative-cycle witness"
            raise ValueError(msg)
        cursor = changed

        def prev(j: int) -> Arc:
            arc = back[j]
            if arc is None:
                msg = "incomplete negative-cycle witness"
                raise ValueError(msg)
            return arc

        for _ in range(NODES):
            cursor = prev(cursor)[0]
        start = cursor
        cycle = []
        for _ in range(NODES):
            arc = prev(cursor)
            cycle.append(arc)
            cursor = arc[0]
            if cursor == start:
                break
        if cursor != start or sum(a[2] for a in cycle) >= 0:
            msg = "invalid negative-cycle witness"
            raise ValueError(msg)
        return tuple(dict.fromkeys(-a[3] for a in cycle)), ()


def _away(e: Edge, dirs: tuple[int, ...]) -> tuple[int, int]:
    i,j = e
    a,b = dirs[i], dirs[j]
    return (a,-b) if (j//3-i//3)%3 == 1 else (-a,b)


def _build(*, mutate: bool) -> tuple[Problem, dict[Edge, int]]:
    q = Problem()
    # d in (36,60], x in [d-60,60+d], x+120 <= y < z <= x+240, z-y <120.
    base = (q.le(1,0,60), -q.le(1,0,36), q.le(1,2,60), q.le(2,1,60),
            q.le(2,3,-120), -q.le(4,3,0), q.le(4,2,240), -q.le(3,4,-120))
    for lit in base:
        q.add(lit)
    ids = {
        (i,j): q.fresh() for i,j in combinations(range(len(BEARINGS)), 2)
        if i//3 != j//3 and (i,j) not in SAFE
    }
    q.add(ids[N0])
    q.add(q.le(2,0,60),ids[M0])
    # Every one of these pure fans must be blocked, even after swapping reserves.
    soft = ((3,2,2), (2,3,3)) if mutate else ((3,2,2), (2,3,3), (2,3,4))
    for a,b,c in product(*PERMS, soft):
        row = a+b+c
        q.add(*(k for (i,j),k in ids.items() if row[i] == row[j]))
    for i,j,k in combinations(range(len(BEARINGS)), 3):
        tri = ((i,j),(i,k),(j,k))
        if all(e in ids for e in tri):
            q.add(*(-ids[e] for e in tri))
    dirs = tuple(q.fresh() for _ in BEARINGS)
    incident: list[list[tuple[int, int]]] = [[] for _ in BEARINGS]
    for e,lit in ids.items():
        small = q.angle(e,90)
        for k in e:
            incident[k].append((lit,small))
    for e,lit in ids.items():
        i,j = e
        u,v = _away(e, dirs)
        if j//3 == 2:  # only the hard-hard pair may have a near edge
            q.add(-lit,-q.angle(e,60))
        q.add(-lit,-q.angle(e,120),u,v)
        q.add(-lit,-q.angle(e,95),u)
        q.add(-lit,-q.angle(e,95),v)
        turn = q.angle(e,97)
        for target,sign in ((j,u),(i,v)):
            for other,angle in incident[target]:
                q.add(-lit,-turn,-other,-angle,sign)
    return q,ids


def _run(*, mutate: bool, cnf: Path | None) -> None:
    q,ids = _build(mutate=mutate)
    with Glucose4(bootstrap_with=q.cnf) as sat:
        for step in range(MEM):
            if not sat.solve():
                stdout.write(f"UNSAT: {step} exact angular cuts, {len(q.cnf)} clauses.\n")
                if cnf is not None:
                    cnf.write_text(f"p cnf {q.nvars} {len(q.cnf)}\n"+"".join(
                        " ".join(map(str,c))+" 0\n" for c in q.cnf
                    ), encoding="ascii")
                return
            model = sat.get_model()
            if model is None:
                msg = "missing Boolean model"
                raise ValueError(msg)
            s = set(model)
            cut, values = q.theory(s)
            if cut is None:
                far = tuple(e for e,k in ids.items() if k in s)
                msg = f"abstract survivor {values=} (fifth degrees), {far=}"
                raise ValueError(msg)
            q.add(*cut)
            sat.add_clause(cut)
    msg = "angular cut budget exhausted"
    raise ValueError(msg)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--mutate", action="store_true")
    parser.add_argument("--cnf", type=Path)
    args = parser.parse_args()
    _run(mutate=args.mutate, cnf=args.cnf)
