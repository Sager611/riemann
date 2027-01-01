"""Independent stdlib replay of the exported Cartesian witnesses."""
import csv
from itertools import combinations
import json
from math import atan2, cos, degrees, dist, hypot, radians, sin, sqrt
from pathlib import Path
from typing import TypedDict


class Witness(TypedDict):
    n: int
    r: float
    g: float
    omission: str
    minimum: float
    points: list[list[float]]


CASES = ((.322, .30), (.3277, .30), (.3277, .29), (.331, .29),
         (.331, .285), (1/3, .285))
NS = (4, 6, 8, 12)
WIDTH = 120.04


def score(w: Witness) -> dict[str, float]:
    n, r, g, word, p = w["n"], w["r"], w["g"], w["omission"], w["points"]
    if len(word) != n or not set(word) <= set("012") or len(p) != 4*n:
        raise ValueError("wrong site/omission count")
    if any(len(x) != 4 or not all(abs(v) < 1 for v in x) for x in p):
        raise ValueError("invalid point")
    contacts = [[sqrt(r)*cos(radians(k*120)), sqrt(r)*sin(radians(k*120)), 0., 0.]
                for k in range(3)]
    def angle(x: list[float], start: float) -> float:
        mid = radians(start + WIDTH/2)
        return WIDTH/2 + degrees(atan2(x[3]*cos(mid)-x[2]*sin(mid),
                                      x[2]*cos(mid)+x[3]*sin(mid)))
    angles = [angle(p[2*i+e], start) for i, start in enumerate(
              [120*j/n+120*k for j in range(n) for k in range(3) if k != int(word[j])])
              for e in range(2)]
    return dict(minimum=min(dist(a, b) for a, b in zip(p[::2], p[1::2])),
                norm2_slack=r-max(sum(v*v for v in x) for x in p),
                height_slack=min(hypot(x[2], x[3]) for x in p)-g,
                window_slack_deg=min(min(t, WIDTH-t) for t in angles),
                site_site_dist_slack=1-max(dist(a, b) for a, b in combinations(p, 2)),
                site_contact_dist_slack=1-max(dist(a, b) for a in p for b in contacts),
                contact_contact_dist_slack=1-sqrt(3*r))


def tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def main() -> None:
    root = Path(__file__).parent
    witnesses: list[Witness] = json.loads((root/"witnesses.json").read_text())
    summary = tsv(root/"cells.tsv")
    expected = [(n, r, g) for n in NS for r, g in CASES]
    if [(w["n"], w["r"], w["g"]) for w in witnesses] != expected or len(summary) != len(expected):
        raise ValueError("witnesses/summary do not match pilot grid")
    above = 0
    for w, row in zip(witnesses, summary, strict=True):
        n, r, g = w["n"], w["r"], w["g"]
        m = score(w)
        if (abs(m["minimum"]-w["minimum"]) > 2e-14
                or min(v for k, v in m.items() if k != "minimum") < 0):
            raise ValueError((n, r, g, m))
        if (int(row["n"]), float(row["r"]), float(row["g"]), row["omission"],
            row["triangle_gaps_deg"]) != (n, r, g, w["omission"], "120,120,120"):
            raise ValueError(("summary geometry", n, r, g))
        if any(abs(float(row[k])-v) > 2e-14 for k, v in m.items()):
            raise ValueError(("summary residuals", n, r, g))
        trials = tsv(root/f"cells/n{n}-{CASES.index((r, g))+1}.tsv")
        best = row | {"trial": "best:"+row["trial"]}
        if ([t["trial"] for t in trials[:-1]] != list(map(str, range(1, 9)))
                or trials[-1] != best or any(float(t["minimum"]) > m["minimum"]+2e-14 for t in trials)
                or not any(t["omission"] == "2"*n for t in trials[:-1])
                or not any(t["omission"] != "2"*n for t in trials[:-1])):
            raise ValueError(("trial summary", n, r, g))
        above += m["minimum"] > .9999
    print(f"Numerical replay: {len(witnesses)} feasible witnesses, {above} strictly above .9999.")


if __name__ == "__main__":
    main()
