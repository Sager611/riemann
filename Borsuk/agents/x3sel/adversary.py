"""Bounded exact CEGAR on three b-rotated lower-row harmonic lifts."""
# ruff: noqa: INP001
from argparse import ArgumentParser
from dataclasses import dataclass
from fractions import Fraction as Q
from itertools import combinations
from sys import stdout

from pysat.solvers import Solver

from fans import Edge, Pattern, Point, require
from loans import common_axis, neighbours
from packed import Triple, options, turn, wedge

from adaptive import first_extension, pure_axis
from harmonic import STRETCH, TILTS, points
from skew import Position, _d2, _integers, _owner, _sq, certify
from third import Instance

MAX_CUTS = 32


def _rotate_b(p: Position, n: int) -> Position:
    a, b, c, d = p
    for _ in range(n):
        # tan(delta/2)/sqrt(3)=1/5, so cos(delta)=11/14, sin(delta)/sqrt(3)=5/14.
        c, d = (16*c-10*d)/14, (10*c+6*d)/14
    return a, b, c, d


@dataclass(frozen=True)
class Pool:
    """Metric integers at raw diameter cap 1, excluding too-long pairs from G_T."""

    coords: tuple[Position, ...]
    contacts: tuple[Position, ...]
    rows: tuple[Point, ...]
    owners: Pattern
    far: tuple[Edge, ...]
    incompatible: tuple[Edge, ...]

    @classmethod
    def build(cls) -> "Pool":
        """Exact rows, not floating proposals."""
        base = points(STRETCH, TILTS[0])
        cs = base[:3]
        pool = tuple(sorted({_rotate_b(p, n) for p in base[3:] for n in range(3)}))
        scale, rows = _integers(cs + pool)
        top = scale*scale
        ids = tuple(i for i, p in enumerate(rows[3:]) if 16*_sq(p[2:]) > top)
        coords = tuple(pool[i] for i in ids)
        pts = tuple(rows[i+3] for i in ids)
        own = tuple(_owner(x) for x in coords)
        require(all(j is not None for j in own), "strict owners")
        require(all(_d2(p, w) < top for p in pts for w in rows[:3]), "contact cap")
        # All selected patch points have all five actual colours against the contacts.
        require(all(10**6*_d2(p, w) < 998001*top for p in pts for w in rows[:3]),
                "actual lists")
        far, incompatible = [], []
        for i, j in combinations(range(len(pts)), 2):
            q = _d2(pts[i], pts[j])
            if q > top:
                incompatible.append((i, j))
            elif 10**6*q >= 998001*top:
                far.append((i, j))
        return cls(coords, cs, pts, tuple(j for j in own if j is not None),
                   tuple(far), tuple(incompatible))

    def subset(self, ids: tuple[int, ...]) -> Instance:
        """Induced raw threshold instance, with contacts only as exterior."""
        ps = tuple(self.rows[i] for i in ids)
        index = {j: i for i, j in enumerate(ids)}
        es = {(index[i], index[j]) for i, j in self.far if i in index and j in index}
        return Instance(ps, es, tuple(self.owners[i] for i in ids),
                        neighbours(es, len(ps)), (frozenset(range(5)),) * len(ps))

    def cert(self, ids: tuple[int, ...]) -> Instance:
        """Recheck all actual distances and renormalize the selected subset."""
        return certify(self.contacts + tuple(self.coords[i] for i in ids), gram_den=1)[0]


def _labels(ps: tuple[Point, ...], a: tuple[int, int]) -> Pattern:
    b, c = turn(a, 2), turn(a, 4)
    wedges = ((a, b), (b, c), (c, a))
    return tuple(next(i for i, (lo, hi) in enumerate(wedges) if wedge(p[2:], lo, hi))
                 for p in ps)


def _cover(pool: Pool, solver: Solver) -> bool:
    """Add every pure common-angle killing condition, with exact ties."""
    n = len(pool.rows)
    for i, j in pool.incompatible:
        solver.add_clause([-i-1, -j-1])
    for i, (x, y) in enumerate(pool.far, start=n+1):
        solver.add_clause([-i, x+1])
        solver.add_clause([-i, y+1])
    for start in sorted({p[2:] for p in pool.rows}):
        cols = _labels(pool.rows, start)
        reject = [i for i, (x, y) in enumerate(pool.far, start=n+1) if cols[x] == cols[y]]
        if not reject:
            return False
        solver.add_clause(reject)
    return True


def _extend(pool: Pool, model: list[int]) -> tuple[int, ...]:
    """Enlarge a model without losing any of its positive cover clauses."""
    n = len(pool.rows)
    bad = neighbours(set(pool.incompatible), n)
    mask = sum(1 << (i-1) for i in model if 1 <= i <= n)
    for i in range(n):
        if not (mask & bad[i]):
            mask |= 1 << i
    return tuple(i for i in range(n) if mask & (1 << i))


def _cut(pool: Pool, ins: Instance, fs: Triple) -> list[int]:
    """One global witness fan: any counterexample must pick a monochromatic edge."""
    dirs, opts = options(ins.points, ins.owners, ins.adj)
    cols = [0]*len(pool.rows)
    for j, f in enumerate(fs):
        _, hi, k = opts[j][f][1][0]
        a = turn(dirs[hi], k)
        ls = _labels(ins.points, a)
        b = sum(1 << i for i, l in enumerate(ls) if ins.owners[i] == j and l == 1)
        first, second = (3, 4) if b == f.r3 else (4, 3)
        labels = (j, first, second)
        for i, tag in enumerate(_labels(pool.rows, a)):
            if pool.owners[i] == j:
                cols[i] = labels[tag]
        require(all((1 << i) & f.r3 if labels[l] == 3 else not (1 << i) & f.r3
                    for i, l in enumerate(ls) if ins.owners[i] == j), "reserve witness")
    n = len(pool.rows)
    return [i for i, (u, v) in enumerate(pool.far, start=n+1)
            if cols[u] in (3, 4) and cols[u] == cols[v]]


def _mutate_pure(pool: Pool, ids: tuple[int, ...]) -> tuple[int, ...]:
    def pure(zs: tuple[int, ...]) -> bool:
        return pure_axis(pool.subset(zs))

    for i in ids:
        moved = tuple(j for j in ids if i != j)
        if not pure(moved):
            ids = moved
    for i in ids:
        require(pure(tuple(j for j in ids if i != j)), "deletion-minimal")
    return ids


def _run(*, mutate: bool) -> None:
    pool = Pool.build()
    stdout.write(f"pool {len(pool.rows)}, far={len(pool.far)}, "
                 f"incompatible={len(pool.incompatible)}\n")
    with Solver(name="g4") as solver:
        if not _cover(pool, solver):
            stdout.write("Common pure angle works on whole pair-filtered pool.\n")
            return
        for k in range(MAX_CUTS):
            if not solver.solve():
                stdout.write(f"Solver pool-UNSAT at {k} witnessed independent cuts.\n")
                return
            model = solver.get_model()
            if model is None:
                msg = "SAT without model"
                raise RuntimeError(msg)
            ids = _extend(pool, model)
            ins = pool.subset(ids)
            require(not pure_axis(ins), "pure cover replay")
            if k == 0:
                cert = pool.cert(ids)
                require(not pure_axis(cert), "renormalized pure cover")
                sa = common_axis(cert.points, cert.owners, cert.adj)
                stdout.write(f"Pure blocker {len(ids)}, shared labelled axis={sa}\n")
                if mutate:
                    small = _mutate_pure(pool, ids)
                    stdout.write(f"raw deletion-minimal pure subset={small}\n")
            fs = first_extension(ins)
            if fs is None:
                cert = pool.cert(ids)
                require(first_extension(cert) is None, "renormalized exact obstruction")
                stdout.write(f"All-pattern obstruction indices={ids}\n")
                return
            clause = _cut(pool, ins, fs)
            solver.add_clause(clause)
        stdout.write(f"Cut cap {MAX_CUTS}; not an exclusion.\n")


def _main() -> None:
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--mutate", action="store_true", help="test pure-blocker deletions")
    _run(mutate=parser.parse_args().mutate)


if __name__ == "__main__":
    _main()
