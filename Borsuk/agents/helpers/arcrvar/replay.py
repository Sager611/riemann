"""Independent scalar replay of every saved witness; no optimizer imports."""
from __future__ import annotations

import csv
from itertools import combinations
import json
from math import acos, cos, degrees, dist, fsum, isfinite, radians, sin, sqrt
from pathlib import Path
from typing import TypeAlias

Value: TypeAlias = str | int | float | list[float] | list[list[float]]
Record: TypeAlias = dict[str, Value]
ROOT = Path(__file__).resolve().parent
NS = (4, 6, 8, 12)
SLABS = ((.322, .3277, .30), (.3277, .331, .29), (.331, 1 / 3, .285))
KEYS = {f"{n}-{slab}" for n in NS for slab in range(3)}


def num(row: Record, field: str) -> float:
    v = row[field]
    assert isinstance(v, (int, float)) and isfinite(v), (field, v)
    return float(v)


def replay(key: str, row: Record) -> float:
    n, slab = (int(t) for t in key.split("-"))
    assert num(row, "n") == n and num(row, "slab") == slab
    low, high, g = SLABS[slab]
    r = num(row, "r")
    assert low <= r <= high and num(row, "g") == g
    word = row["word"]
    assert isinstance(word, str) and len(word) == n and set(word) <= set("012")
    gaps = [num(row, f"gap{k}") for k in range(3)]
    A = degrees(acos(1 - .5 / r))
    assert abs(fsum(gaps) - 360.) < 2e-12
    gap_excess = max(max(gaps) - A, 360 - 2 * A - min(gaps))
    assert gap_excess <= 2e-12 and max(gaps) < 180.
    u = row["weights"]
    assert isinstance(u, list) and len(u) == 3 and all(isinstance(t, (int, float)) for t in u)
    assert min(u) >= 0. and abs(fsum(u) - 1.) <= 1e-14
    assert max(abs(p - (A - (3 * A - 360) * t)) for p, t in zip(gaps, u)) < 2e-12
    contacts = [(sqrt(r) * cos(radians(a)), sqrt(r) * sin(radians(a)), 0., 0.)
                for a in (0., gaps[0], gaps[0] + gaps[1])]
    cd = max(dist(a, b)**2 - 1 for a, b in combinations(contacts, 2))
    assert cd <= 2e-14
    points: list[tuple[float, float, float, float]] = []
    norm, wh, win = [], [], []
    windows = [120 * j / n + 120 * k for j in range(n) for k in range(3)
               if str(k) != word[j] for _ in range(2)]
    sites = row["sites"]
    assert isinstance(sites, list) and len(sites) == 4 * n
    for start, site in zip(windows, sites):
        assert isinstance(site, list) and len(site) == 4 and all(isfinite(t) for t in site)
        x, y, h, a = site
        p = x, y, h * cos(radians(a)), h * sin(radians(a))
        points.append(p)
        norm.append(fsum(t * t for t in p) - r)
        wh.append(g - h)
        win.append(max(start - a, a - (start + 120.04)))
    sd = max(dist(a, b)**2 - 1 for a, b in combinations(points, 2))
    sc = max(dist(a, b)**2 - 1 for a in points for b in contacts)
    minimum = min(dist(a, b) for a, b in zip(points[::2], points[1::2]))
    residuals = dict(site_norm2_excess=max(norm), site_d2_excess=sd,
                     site_contact_d2_excess=sc, height_shortfall=max(wh),
                     window_deg_excess=max(win), triangle_gap_deg_excess=gap_excess,
                     contact_d2_excess=cd, minimum=minimum)
    for field, measured in residuals.items():
        assert abs(num(row, field) - measured) < 2e-12, (key, field, measured, row[field])
    for field, measured in residuals.items():
        if field not in ("triangle_gap_deg_excess", "contact_d2_excess", "minimum"):
            assert measured < -1e-10, (key, field, measured)
    return minimum


def main() -> None:
    data: dict[str, dict[str, Record]] = {
        group: json.loads((ROOT / f"{group}.json").read_text())
        for group in ("best", "structured", "varied")}
    with (ROOT / "pilot.tsv").open() as stream:
        tab = {f"{r['n']}-{r['slab']}": r for r in csv.DictReader(stream, dialect="excel-tab")}
    assert set(tab) == KEYS and all(set(rows) == KEYS for rows in data.values())
    for key in sorted(KEYS, key=lambda s: [int(t) for t in s.split("-")]):
        b, s, v = (data[g][key] for g in ("best", "structured", "varied"))
        results = [replay(key, row) for row in (b, s, v)]
        assert abs(results[0] - max(results[1:])) < 2e-12
        assert num(b, "completed") == 12 and num(s, "restart") < 4 <= num(v, "restart")
        assert s["word"] == "2" * int(num(s, "n")) and v["word"] != s["word"]
        for field, value in tab[key].items():
            assert str(b[field]) == value, (key, field)
        print(key, *(f"{value:.12f}" for value in results))
    print("Replayed 36 witness rows; best / structured / varied; numerical only.")


if __name__ == "__main__":
    main()
