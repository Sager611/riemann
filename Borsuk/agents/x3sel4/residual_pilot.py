"""Bounded search for surviving angular obstructions, not a geometric test."""

# ruff: noqa: INP001, PLR2004
from argparse import ArgumentParser
from functools import lru_cache
from itertools import combinations, permutations, product
from math import acos, asin, cos, degrees, radians, sqrt
from random import Random
from sys import stdout

from pysat.solvers import Glucose4

from mixed_check import Edge, Rows, _patterns


def _shift(a: int, b: int) -> int:
    return (a-b+180)%360-180


def _row(r: float) -> tuple[float, ...]:
    c = r-.0625
    psi = degrees(asin((1-2*r)/(2*sqrt(r*c))))
    m = degrees(acos(1-1/(2*r)))
    qs = tuple((.998001-2*r+.125*cos(radians(a)))/(2*c) for a in range(91))
    return (*(min(m, 2*psi+degrees(acos(q))) if q <= 1 else -1000. for q in qs), m)


def _frames(*, ab: bool, trials: int) -> tuple[Rows, ...]:
    rand = Random(83+ab)
    rows = []
    for _ in range(trials):
        d = rand.randint(37, 60) if ab else rand.randint(0, 60)
        if ab:
            pole = rand.randint(d-60, 60+d)
            y, z = sorted(rand.sample(range(120, 241), 2))
            while z-y >= 120:
                y, z = sorted(rand.sample(range(120, 241), 2))
            c = (pole, pole+y, pole+z)
        else:
            u = rand.randint(37, 60)*rand.choice((-1,1))
            v = rand.randint(120, 240)
            w = rand.choice((rand.randint(120, 240), rand.randint(v+120, v+240)))
            if w > 360:
                w -= 360
            c = (u,u+v) if rand.randrange(2) == 0 else (u,u+v,u+w)
            if len(set(q%360 for q in c)) != len(c):
                continue
        rows.append(((0, 120, 240), (d,d+120,d+240), c))
    return tuple(rows)


def _same(row: tuple[int, ...], e: Edge, f: Edge) -> bool:
    for (x,y),(z,w) in ((e,f),(f,e)):
        for a,b,c,d in ((x,y,z,w),(y,x,w,z)):
            for s in (-1,1):
                if (s*(row[c]-row[a]))%360 != 120:
                    continue
                u, v = (s*(row[b]-row[a]))%360, (s*(row[d]-row[c]))%360
                if 37 <= u <= 60 <= v <= 120-u:
                    return True
    return False


def _orient(sat: Glucose4, i: int, e: Edge, angle: int, narrow: list[list[int]]) -> None:
    x, y = e
    u, v = 32+x, 32+y
    if (y//3-x//3)%3 == 2:
        u = -u
    else:
        v = -v
    if angle <= 120:
        sat.add_clause([-i, u, v])
    if angle <= 95:
        sat.add_clause([-i, u])
        sat.add_clause([-i, v])
    elif angle <= 97:
        for j in narrow[y]:
            sat.add_clause([-i,-j,u])
        for j in narrow[x]:
            sat.add_clause([-i,-j,v])


def _clauses(sat: Glucose4, row: tuple[int, ...], ids: dict[Edge, int]) -> None:
    angles = {e: abs(_shift(row[e[0]],row[e[1]])) for e in ids}
    narrow: list[list[int]] = [[] for _ in row]
    for (x,y), i in ids.items():
        if angles[x,y] <= 90:
            narrow[x].append(i)
            narrow[y].append(i)
    for e, i in ids.items():
        _orient(sat, i, e, angles[e], narrow)
    for e,f in combinations(ids, 2):
        x,y = e
        z,w = f
        wide = abs(_shift(row[x],row[z])) >= 120 and abs(_shift(row[y],row[w])) >= 120
        if x//3 != z//3 or y//3 != w//3 or not wide:
            continue
        u,v = sorted((angles[e], angles[f]))
        opposite = _shift(row[x],row[y])*_shift(row[z],row[w])<0
        if v <= 60 or (u <= 60 <= v <= 84 and opposite) or _same(row, e, f):
            sat.add_clause([-ids[e],-ids[f]])
    for a,b,c in combinations(range(len(row)), 3):
        tri = ((a,b),(b,c),(a,c))
        if all(e in ids for e in tri):
            sat.add_clause([-ids[e] for e in tri])
    d = row[3]
    for j in range(3):
        n, m, p = (j,j+3), ((j+1)%3,j+3), (j,3+(j-1)%3)
        if m in ids and p in ids:
            if d >= 45:
                sat.add_clause([-ids[m],-ids[p]])
            elif n in ids:
                sat.add_clause([-ids[n],-ids[m],-ids[p]])


def _search(rows: tuple[Rows, ...], *, ab: bool) -> None:
    gap_rows = tuple(_row(.3042+(.329-.3042)*i/100) for i in range(101))

    @lru_cache(maxsize=6000)
    def fits(a: tuple[int, ...]) -> bool:
        return any(sum(row[i] for i in a) >= 360 for row in gap_rows)

    for bearings in rows:
        row = sum(bearings, ())
        n = len(row)
        edges = {
            (i,j): abs(_shift(row[i],row[j])) for i,j in combinations(range(n),2)
            if i//3 != j//3 and abs(_shift(row[i],row[j])) >= 37
            and (abs(_shift(row[i],row[j])) > 60 or (i//3,j//3)==((0,1) if ab else (0,2)))
        }
        target = (0,3) if ab else (0,6)
        if target not in edges:
            continue
        ids = {e: k for k,e in enumerate(edges,1)}
        words = _patterns(bearings)
        clauses = {tuple(k for (a,b),k in ids.items() if word[a]==word[b]) for word in words}
        if () in clauses:
            continue
        with Glucose4(bootstrap_with=clauses) as sat:
            sat.add_clause([ids[target]])
            _clauses(sat,row,ids)
            while sat.solve():
                model = sat.get_model()
                if model is None:
                    msg = "SAT solver omitted model"
                    raise ValueError(msg)
                picked = set(model)&set(ids.values())
                record: list[tuple[int, int | None]] = [(91,None)]*3
                for (i,j), k in ids.items():
                    t = i//3+j//3-1
                    if k in picked and edges[i,j] < record[t][0]:
                        record[t] = (edges[i,j],k)
                if fits(tuple(sorted(a for a,_ in record))):
                    for e in sorted(picked):
                        if all(any(k in picked-{e} for k in c) for c in clauses):
                            picked.remove(e)
                    keep = tuple((e,edges[e]) for e,k in ids.items() if k in picked)
                    stdout.write(f"{ab=}: {bearings=} {keep=}\n")
                    return
                sat.add_clause([-k for _,k in record if k is not None])
    stdout.write(f"{ab=}: no abstract core in {len(rows)} bounded frames\n")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--trials", type=int, default=750)
    args = parser.parse_args()
    for branch in (False,True):
        _search(_frames(ab=branch,trials=args.trials), ab=branch)
