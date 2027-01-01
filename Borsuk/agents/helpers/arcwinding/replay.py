"""Independent scalar replay of a saved cycle; summarize the fixed pilot."""
import csv
import json
import sys
from itertools import combinations
from math import acos, cos, dist, isfinite, pi, sin, sqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent


def replay(path: Path) -> float:
    data = json.loads(path.read_text())
    q, r, shape, owners, params = (data[k] for k in ("q", "r", "shape", "owners", "parameters"))
    assert len(params) == 6*q and len(owners) == q and set(owners) <= {0, 1, 2}
    assert all(isfinite(v) for row in params for v in row)
    alpha = 2*pi/3 if shape == "eq" else acos(1-1/(2*r))
    contacts = [(sqrt(r)*cos(a), sqrt(r)*sin(a), 0., 0.) for a in (0., alpha, -alpha)]
    winding = 2*pi*(q-1)
    lift = [row[3]+winding*(i//6)/q for i, row in enumerate(params)]
    for i in range(q):
        a, b, c, d, e, f = lift[6*i:6*i+6]
        nxt = lift[6*i+6] if i+1 < q else lift[0]+winding
        assert a < b and c < d and e < f and nxt < a+2*pi
        assert b <= c+3e-13 and d <= e+3e-13 and f <= nxt+3e-13
    sites = [(x, y, h*cos(a), h*sin(a)) for (x,y,h,_), a in zip(params, lift)]
    assert min(row[2] for row in params) >= .27-3e-13
    assert max(sum(v*v for v in x) for x in sites) <= r+3e-13
    assert max(dist(x, y) for x, y in combinations(sites+contacts, 2)) <= 1.+3e-13
    for i,j in enumerate(owners):
        for x in sites[6*i+4:6*i+6]:
            dots = [x[0]*p[0]+x[1]*p[1] for p in contacts]
            assert max(dots)-dots[j] <= 3e-13
    actual = min(dist(x, y) for x, y in zip(sites[::2], sites[1::2]))
    assert abs(actual-data["minimum"]) <= 3e-13
    print(f"q={q} r={r:.12g} {shape} owners={''.join(map(str, owners))} min={actual:.12f}")
    return actual


def table() -> None:
    cells: dict[tuple[int, str, str], list[float]] = {}
    with (HERE/"starts.csv").open() as f:
        for row in csv.DictReader(f):
            assert float(row["violation"]) <= 3e-13
            key = (int(row["q"]), row["r"], row["shape"])
            cells.setdefault(key, []).append(float(row["minimum"]))
    radii = (".322", ".3277", ".331", "1/3")
    keys = ("0.322", "0.3277", "0.331", "0.333333333333")
    rows = ["Numerical: best actual feasible designated length of eight starts per cell.",
            "", "| q | "+ " | ".join(f"{r} {s}" for r in radii for s in ("eq", "ext"))+" |",
            "|"+"---:|"*9]
    for q in (5, 7, 9, 11):
        vals = [cells.get((q,r,s), []) for r in keys for s in ("eq", "ext")]
        rows.append(f"| {q} | "+" | ".join(f"{max(v):.6f} ({len(v)}/8)" if 0 < len(v) < 8
                    else f"{max(v):.6f}" if v else "—" for v in vals)+" |")
    (HERE/"TABLE.md").write_text("\n".join(rows)+"\n")
    print(f"{sum(map(len, cells.values()))} starts, {len(cells)} cells")


if __name__ == "__main__":
    replay(Path(sys.argv[1]) if len(sys.argv)>1 else HERE/"best.json")
    table()
