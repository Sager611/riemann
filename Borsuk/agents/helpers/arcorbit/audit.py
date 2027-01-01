"""Independent scalar replay with a conservative 1e-10 numerical guard."""
import json
from itertools import combinations
from math import ceil, cos, dist, pi, sin, sqrt
from pathlib import Path
from typing import TypedDict

EPS = 1.e-10
T = .9999
TURN = 2*pi


class Input(TypedDict):
    shape: str
    m: int
    seed: int
    owners: list[int]
    polar: list[list[float]]
    loss: float
    status: int


class Check(TypedDict):
    strict: bool
    greedy: bool
    worst: float
    shortest: float
    gate: float
    radius: float
    owner: float
    angle: float


def audit(row: Input) -> Check:
    m = row["m"]
    r, g = (.322, .300) if row["shape"] == "extreme" else (1/3, .285)
    # Both frames have two unit contact distances. The third is at most one.
    c = 1-1/(2*r)
    v = sqrt(1-c*c)
    contacts = [(sqrt(r), 0., 0., 0.), (sqrt(r)*c, sqrt(r)*v, 0., 0.),
                (sqrt(r)*c, -sqrt(r)*v, 0., 0.)]
    assert 4*r*(1-c*c) <= 1+EPS
    points = [(x, y, h*cos(t), h*sin(t)) for x, y, h, t in row["polar"]]
    heights = [h for _, _, h, _ in row["polar"]]
    angles = [t for _, _, _, t in row["polar"]]
    n = len(points)
    assert n == 4*m+2 and len(row["owners"]) == m
    d = [(i, j, dist(points[i], points[j])) for i, j in combinations(range(n), 2)]
    worst = max(max(s for _, _, s in d), max(dist(p, q) for p in points for q in contacts))
    shortest = min(dist(points[k], points[k+1]) for k in range(0, n, 2))
    gate = min(heights)-g
    radius = min(r-sum(x*x for x in p) for p in points)
    scores = [[p[0]*q[0]+p[1]*q[1] for q in contacts] for p in points]
    possible = [{k for k in range(3) if max(s)-s[k] <= EPS} for s in scores]
    owner = min(scores[2*m+2+2*i+q][o]-scores[2*m+2+2*i+q][k]
                for i, o in enumerate(row["owners"]) for q in (0, 1)
                for k in range(3) if k != o)
    a, b = angles[:2*m+2:2], angles[1:2*m+2:2]
    e, f = angles[2*m+2::2], angles[2*m+3::2]
    s = [0., *b]
    angle = min([a[i]-s[i] for i in range(m+1)]
                + [b[i]-a[i] for i in range(m+1)]
                + [179.5*pi/180-(b[i]-s[i]) for i in range(m+1)]
                + [t for i in range(m) for t in (e[i]-b[i+1], f[i]-e[i], s[i]+TURN-f[i])]
                + [t for i in range(m-1) for t in (e[i+1]-e[i], f[i+1]-f[i], f[i]-s[i+3])])

    def could_lie(t: float, left: float, right: float) -> bool:
        k = ceil((left-t)/TURN)
        for j in (k-1, k, k+1):
            # In the files the designated endpoint is the identical angle,
            # hence the unshifted copy is excluded exactly. Treat any other
            # near-boundary lift as inside for this obstruction test.
            if j == 0 and t == right:
                continue
            if left-EPS <= t+j*TURN <= right+EPS:
                return True
        return False

    candidates = [(angles[i], angles[j], bool(possible[i] & possible[j]))
                  for i, j, length in d if length >= T-EPS]
    def blocked(left: float, right: float, owned: bool) -> bool:
        return any((not owned or common) and could_lie(a0, left, right)
                   and could_lie(b0, left, right) for a0, b0, common in candidates)

    strict = min(1-worst, shortest-T, gate, radius, owner, angle) > EPS
    greedy = (strict and not any(blocked(l, u, False) for l, u in zip(s, b))
              and not any(blocked(l, u, True) for l, u in zip(b[1:], f)))
    return dict(strict=strict, greedy=greedy, worst=worst, shortest=shortest,
                gate=gate, radius=radius, owner=owner, angle=angle)


def main() -> None:
    data = Path(__file__).with_name("attempts.jsonl")
    rows: list[Input] = [json.loads(line) for line in data.read_text().splitlines()]
    assert len(rows) == 48
    for m in (3, 5, 7):
        for shape in ("extreme", "equilateral"):
            cell = [(row, audit(row)) for row in rows if row["shape"] == shape and row["m"] == m]
            assert sorted(row["seed"] for row, _ in cell) == list(range(8))
            strict = sum(a["strict"] for _, a in cell)
            greedy = [(row, a) for row, a in cell if a["greedy"]]
            print(f"{m} {shape}: strict {strict}/8; greedy {len(greedy)}/8")
            if greedy:
                row, a = max(greedy, key=lambda x: x[1]["shortest"])
                print(f"  seed {row['seed']}, edge {a['shortest']:.12f}, max {a['worst']:.12f}; "
                      f"ball {a['radius']:.3g}, gate {a['gate']:.3g}, owner {a['owner']:.3g}, "
                      f"angle {a['angle']:.3g}")


if __name__ == "__main__":
    main()
