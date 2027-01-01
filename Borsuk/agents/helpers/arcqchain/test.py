"""Numerical H sweep. Exhaustive list search on the threshold graph of each phase."""
from collections import Counter
from dataclasses import dataclass, replace
from itertools import combinations
from typing import TypedDict
from math import acos, atan2, ceil, cos, degrees, dist, hypot, radians, sin, sqrt
from pathlib import Path
import json

HERE = Path(__file__).resolve().parent
T = .9999
MODES = {"base": 7, "H5": 7 | 32, "H4": 7 | 16, "fresh6": 7 | 64}
Pt = tuple[float, float, float, float]
Edge = tuple[int, int]
Why = tuple[str, int, int, int]


class Mode(TypedDict):
    phase: int | None
    fail_counts: dict[str, int]
    examples: dict[str, list[int]]


class Success(Mode):
    colors: str
    upper_by_color: list[float]


class Result(TypedDict):
    id: str
    r: float
    g: float
    n: int
    long: int
    pinned: str
    pinned_edges: list[list[int]]
    pinned_conflicts: list[list[int]]
    empty_contact_lists: list[int]
    input_diameter: float
    nearest_T: float
    nearest_g: float
    nearest_ray: float | None
    modes: dict[str, Mode]


@dataclass(frozen=True)
class Sample:
    name: str
    r: float
    gate: float
    points: list[Pt]  # 0..2 are contacts; remaining indices retain source order.


def gate(r: float) -> float:
    return .300 if r < .3277 else .290 if r < .331 else .285


def contacts(r: float, gaps: tuple[float, float], *, symmetric: bool = False) -> list[Pt]:
    return [(sqrt(r)*cos(a), sqrt(r)*sin(a), 0., 0.)
            for a in (0., gaps[0], -gaps[0] if symmetric else sum(gaps))]


def polar(row: list[float]) -> Pt:
    x, y, h, a = row
    return x, y, h*cos(radians(a)), h*sin(radians(a))


def normalize(pts: list[Pt], target: float) -> list[Pt]:
    out: list[Pt] = []
    for a, b in zip(pts[::2], pts[1::2], strict=True):
        f = target / dist(a, b)
        m = tuple((x+y)*.5 for x, y in zip(a, b, strict=True))
        d = tuple((x-y)*(.5*f) for x, y in zip(a, b, strict=True))
        for sign in (1, -1):
            out.append((m[0]+sign*d[0], m[1]+sign*d[1], m[2]+sign*d[2], m[3]+sign*d[3]))
    return out


def data(dir_name: str, file: str) -> str:
    return (HERE.parent / dir_name / file).read_text()


def extreme(r: float) -> float:
    return acos(1 - 1/(2*r))


def samples() -> list[Sample]:
    r = .322
    u = json.loads(data("arcunit", "witness.json"))
    assert u["r"] == r and u["g"] == gate(r)
    pts = normalize([polar(row) for row in u["sites"]], 1.)
    out = [Sample("arcunit", r, gate(r), contacts(r, (extreme(r),)*2) + pts)]
    r = 1/3
    u = json.loads(data("arcunitend", "witness.json"))
    pts = [tuple(row) for row in u["raw"]]
    if u.get("normalize", True):
        pts = normalize(pts, float(u["target"]))
    out.append(Sample("arcunitend", r, gate(r), contacts(r, (extreme(r),)*2) + pts))

    for family, file in (("arcrext", "best"), ("arcreq", "witnesses"), ("arcrvar", "best")):
        rows = json.loads(data(family, file+".json"))
        if family != "arcrvar":
            rows = {str(i): row for i, row in enumerate(rows)}
        assert len(rows) == (12 if family == "arcrvar" else 24)
        for key, row in rows.items():
            r = float(row["r"])
            if r in (.33333333, .3333333333333333):
                r = 1/3
            if family == "arcrvar":
                a, b = (float(row[k]) for k in ("gap0", "gap1"))
                gaps = radians(a), radians(b)  # nominal stored gaps
            elif family == "arcrext":
                gaps = (extreme(r),)*2
            else:
                gaps = (radians(120.),)*2
            pts = ([tuple(p) for p in row["points"]] if family == "arcreq"
                   else [polar(p) for p in row["sites"]])
            assert len(pts) == 4*row["n"]
            name = f"{family}/{key}/n{row['n']}/srcg{row['g']}"
            out.append(Sample(name, r, gate(r), contacts(r, gaps) + pts))

    blocks: dict[int, list[Pt]] = {0: [], 3: []}
    for line in (HERE.parent.parent / "borsukchain4/six.tsv").read_text().splitlines():
        j, a, b, c, d = map(int, line.split())
        blocks[j].append((a/1e11, b/1e11, c/1e11, d/1e11))
    for j, block in blocks.items():
        assert len(block) == 36
        r = .322 if j == 0 else 1/3
        pts = contacts(r, (extreme(r),)*2, symmetric=True) + block
        out.append(Sample(f"six/{j}", r, gate(r), pts))
        out.append(Sample(f"six/{j}/g.27", r, .27, pts))
    assert len(out) == 66
    return out


def masks(angles: list[float], pinned: list[int], phase: int, third: int) -> list[int]:
    sectors = (16, 32, third, 7)
    return [1 << p if p >= 0 else sectors[int((a-phase) % 360 // 90) % 4]
            for a, p in zip(angles, pinned, strict=True)]


def solve(domains: list[int], adj: list[list[int]], pinned: list[int]) -> tuple[list[int], Why | None]:
    todo = [i for i, m in enumerate(domains) if m.bit_count() == 1]
    while todo:
        i = todo.pop()
        b = domains[i]
        for j in adj[i]:
            m = domains[j]
            if not (b & m):
                continue
            n = m ^ b
            if not n:
                return [], ("pinned2" if pinned[i] >= 0 and pinned[j] >= 0 else
                            "pinned1" if max(pinned[i], pinned[j]) >= 0 else "neither",
                            i, j, b.bit_length()-1)
            domains[j] = n
            if n.bit_count() == 1:
                todo.append(j)
    candidates = [i for i, m in enumerate(domains) if m.bit_count() > 1
                  and any(domains[j] & m for j in adj[i])]
    if not candidates:
        return [(m & -m).bit_length()-1 for m in domains], None
    i = min(candidates, key=lambda j: (domains[j].bit_count(), -len(adj[j]), j))
    m = domains[i]
    while m:
        b = m & -m
        branch = domains.copy()
        branch[i] = b
        colors, _ = solve(branch, adj, pinned)
        if colors:
            return colors, None
        m ^= b
    return [], ("exhaustion", i, -1, -1)


def upper(d: float) -> float:
    return ceil((d+1e-12)*1e10)/1e10


def sweep(s: Sample) -> Result:
    pts = s.points
    n = len(pts)
    h = [hypot(p[2], p[3]) for p in pts]
    angles = [degrees(atan2(p[3], p[2])) for p in pts]
    pinned = [max(range(3), key=lambda k: p[0]*pts[k][0] + p[1]*pts[k][1])
              if h[i] < s.gate else -1 for i, p in enumerate(pts)]
    assert pinned[:3] == [0, 1, 2]
    distances = [(i, j, dist(pts[i], pts[j])) for i, j in combinations(range(n), 2)]
    adj: list[list[int]] = [[] for _ in pts]
    edges: list[Edge] = []
    for i, j, d in distances:
        if d > T:
            adj[i].append(j)
            adj[j].append(i)
            edges.append((i, j))
    empty = [i for i in range(n) if pinned[i] < 0 and {pinned[j] for j in adj[i]} >= {0, 1, 2}]
    assert max(d for _, _, d in distances) < 1+1e-8
    assert max(sum(x*x for x in p) for p in pts) < s.r+1e-8
    modes: dict[str, Mode] = {}
    for mode, third in MODES.items():
        counts: Counter[str] = Counter()
        examples: dict[str, list[int]] = {}
        for phase in range(360):
            original = masks(angles, pinned, phase, third)
            # Flag each kind of direct same-singleton edge, even if another blocks first.
            for k in sorted({sum(pinned[v] >= 0 for v in (i, j))
                             for i, j in edges if original[i] == original[j]
                             and original[i].bit_count() == 1}):
                counts[f"direct{k}"] += 1
                if f"direct{k}" not in examples:
                    i, j = next((i, j) for i, j in edges
                                if sum(pinned[v] >= 0 for v in (i, j)) == k
                                and original[i] == original[j] and original[i].bit_count() == 1)
                    examples[f"direct{k}"] = [phase, i, j, original[i].bit_length()-1]
            colors, why = solve(original.copy(), adj, pinned)
            if colors:
                assert all(m & (1 << c) for m, c in zip(original, colors, strict=True))
                assert all(colors[i] != colors[j] for i, j in edges)
                widths = [0.] * 7
                for i, j, d in distances:
                    if colors[i] == colors[j]:
                        c = colors[i]
                        widths[c] = max(widths[c], d)
                assert max(widths) <= T
                success: Success = {"phase": phase, "colors": "".join(map(str, colors)),
                               "upper_by_color": [upper(d) if d else 0. for d in widths],
                               "fail_counts": dict(counts), "examples": examples}
                modes[mode] = success
                break
            assert why is not None
            label, i, j, c = why
            counts[label] += 1
            examples.setdefault(label, [phase, i, j, c])
        else:
            modes[mode] = {"phase": None, "fail_counts": dict(counts), "examples": examples}
    return {"id": s.name, "r": s.r, "g": s.gate, "n": n,
            "long": len(edges), "pinned": "".join(str(i) if i >= 0 else "." for i in pinned),
            "pinned_edges": [[i,j] for i,j in edges if max(pinned[i], pinned[j]) >= 0],
            "pinned_conflicts": [[i,j] for i,j in edges if pinned[i] == pinned[j] >= 0],
            "empty_contact_lists": empty,
            "input_diameter": max(d for _, _, d in distances),
            "nearest_T": min(abs(d-T) for _,_,d in distances),
            "nearest_g": min(abs(hi-s.gate) for hi in h),
            "nearest_ray": min((abs(a-round(a)) for a,p in zip(angles,pinned,strict=True) if p < 0),
                               default=None),
            "modes": modes}


def feasible(domains: dict[int, set[int]], neighbors: list[set[int]]) -> bool:
    """Independent decision replay: peel easy sites, then branch on a site."""
    free = set(domains)
    while True:
        if any(not domains[i] for i in free):
            return False
        easy = {i for i in free if len(domains[i]) > len(neighbors[i] & free)}
        if not easy:
            break
        free -= easy
    if not free:
        return True
    i = min(free, key=lambda j: (len(domains[j]), -len(neighbors[j] & free)))
    free.remove(i)
    for c in sorted(domains[i]):
        if feasible({j: domains[j] - {c} if j in neighbors[i] else domains[j]
                     for j in free}, neighbors):
            return True
    return False


def replay(path: Path, inputs: list[Sample]) -> None:
    rows = path.read_text().splitlines()
    total = 0
    for s, line in zip(inputs, rows, strict=True):
        row = json.loads(line)
        assert s.name == row["id"]
        pts = s.points
        owners = [min(range(3), key=lambda k: dist(p, pts[k])) if hypot(p[2], p[3]) < s.gate
                  else -1 for p in pts]
        distances = [(i, j, dist(pts[i], pts[j])) for i, j in combinations(range(len(pts)), 2)]
        adj = [set() for _ in pts]
        for i, j, d in distances:
            if d > T:
                adj[i].add(j)
                adj[j].add(i)
        assert row["long"] == sum(map(len, adj))//2
        assert row["pinned_conflicts"] == [[i, j] for i, j, d in distances
                                            if d > T and owners[i] == owners[j] >= 0]
        for mode, third in MODES.items():
            m = row["modes"][mode]
            win = m["phase"]
            third_set = {c for c in range(7) if third & (1 << c)}
            for phase in range(360 if win is None else win+1):
                total += 1
                dom: dict[int, set[int]] = {}
                for i, p in enumerate(pts):
                    if owners[i] >= 0:
                        dom[i] = {owners[i]}
                    else:
                        a = (degrees(atan2(p[3], p[2]))-phase) % 360
                        dom[i] = ({4} if a < 90 or a == 360 else {5} if a < 180 else
                                  third_set if a < 270 else {0, 1, 2})
                if phase != win:
                    assert not feasible(dom, adj), (s.name, mode, phase)
                else:
                    colors = list(map(int, m["colors"]))
                    assert len(colors) == len(pts) and all(c in dom[i] for i, c in enumerate(colors))
                    assert all(colors[i] != colors[j] or d <= min(T, m["upper_by_color"][colors[i]])
                               for i, j, d in distances)
    print(f"Numerical replay {path.name}: {len(rows)} rows; {total} phase decisions.", flush=True)


def run(path: Path, inputs: list[Sample]) -> None:
    with path.open("w") as out:
        for s in inputs:
            row = sweep(s)
            out.write(json.dumps(row, separators=(",", ":"), allow_nan=False)+"\n")
            out.flush()
    replay(path, inputs)


def main() -> None:
    inputs = samples()
    run(HERE / "uniform37.jsonl", [replace(s, gate=.37) for s in inputs if s.gate != .27])
    run(HERE / "assignments.jsonl", inputs)


if __name__ == "__main__":
    main()
