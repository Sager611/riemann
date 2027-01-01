"""Independent scalar replay of the saved R_n configurations; no optimizer imports."""
from __future__ import annotations

import csv
import json
from itertools import combinations
from math import acos, cos, degrees, dist, isclose, pi, radians, sin, sqrt
from pathlib import Path
from typing import TypeAlias, TypedDict

Point: TypeAlias = tuple[float, float, float, float]
ROOT = Path(__file__).resolve().parent
W = 120.04
T = .9999


class Record(TypedDict):
    n: int
    anchor: int
    r: float
    g: float
    word: str
    window_deg: float
    target: float
    seed: int
    score: float
    gaps_rad: list[float]
    contacts_xy: list[tuple[float, float]]
    sites: list[Point]


def merged(intervals: list[tuple[float, float]]) -> list[tuple[float, float]]:
    out: list[tuple[float, float]] = []
    for lo, hi in sorted(intervals):
        if out and lo <= out[-1][1]:
            out[-1] = (out[-1][0], max(hi, out[-1][1]))
        else:
            out.append((lo, hi))
    return out


def coverage(bearings: list[float], edges: list[tuple[int, int, float]],
             threshold: float) -> tuple[float, float]:
    intervals: list[tuple[float, float]] = []
    for i, j, length in edges:
        if length <= threshold:
            continue
        a, b = bearings[i], bearings[j]
        span = (b-a) % 360
        if span > 180:
            a = b
            span = 360 - span
        if span > W:
            continue
        start = (a+span-W) % 360
        end = start+W-span
        intervals.append((start, min(end, 360.)))
        if end > 360:
            intervals.append((0., end-360))
    union = merged(intervals)
    total = sum(hi-lo for lo, hi in union)
    events = [(0., 0), (120., 0)]
    for k in range(3):
        base = 120*k
        for lo, hi in union:
            a, b = max(0., lo-base), min(120., hi-base)
            if a < b:
                events.extend(((a, 1), (b, -1)))
    last, count, two = 0., 0, 0.
    for angle, delta in sorted(events):
        if count >= 2:
            two += angle-last
        last, count = angle, count+delta
    return total, two


def replay(record: Record) -> list[int | str | float]:
    n, a = record["n"], record["anchor"]
    r, g, word = record["r"], record["g"], record["word"]
    assert n in (12, 24) and len(word) == n and set(word) <= set("012")
    assert a in (0, 1, 2) and (r, g) == ((.322, .300) if a < 2 else (1/3, .285))
    assert record["target"] == T and record["window_deg"] == W
    sites = record["sites"]
    starts = [120*j/n+120*k for j, omitted in enumerate(word)
              for k in range(3) if str(k) != omitted for _ in range(2)]
    assert len(sites) == len(starts) == 4*n
    a1 = acos(1-.5/r) if a == 0 else 2*pi/3
    gaps = [a1, a1, 2*pi-2*a1]
    assert len(record["gaps_rad"]) == 3 and all(
        isclose(p, q, rel_tol=0., abs_tol=1e-14)
        for p, q in zip(record["gaps_rad"], gaps, strict=True))
    contacts = [(sqrt(r)*cos(t), sqrt(r)*sin(t), 0., 0.) for t in (0., a1, 2*a1)]
    assert all(dist(x, y[:2]) <= 1e-14 for x, y in zip(record["contacts_xy"], contacts, strict=True))
    contact_dist = max(dist(x, y) for x, y in combinations(contacts, 2))
    assert contact_dist <= 1+1e-14  # Analytically fixed contacts can lie exactly at one.
    xyz = [(x, y, h*cos(t), h*sin(t)) for x, y, h, t in sites]
    deg = [degrees(t) for _, _, _, t in sites]
    norm_slack = r-max(sum(c*c for c in point) for point in xyz)
    height_slack = min(h-g for _, _, h, _ in sites)
    window_slack = min(min(b-s, s+W-b) for b, s in zip(deg, starts, strict=True))
    all_edges = [(i, j, dist(xyz[i], xyz[j])) for i, j in combinations(range(len(xyz)), 2)]
    cross_slack = 1-max(d for _, _, d in all_edges)
    contact_slack = 1-max(dist(x, y) for x in xyz for y in contacts)
    minimum = min(dist(xyz[i], xyz[i+1]) for i in range(0, len(xyz), 2))
    assert abs(record["score"]-minimum) < 1e-12
    assert min(norm_slack, height_slack, window_slack, cross_slack, contact_slack) > 1e-9
    cov, res = coverage(deg, all_edges, T)
    cov_low, res_low = coverage(deg, all_edges, minimum-1e-8)
    return [n, a, r, g, word, record["seed"], minimum, *map(degrees, gaps), norm_slack,
            height_slack, window_slack, cross_slack, contact_slack, 1-contact_dist,
            cov, res, cov_low, res_low]


def main() -> None:
    header = ["n", "anchor", "r", "g", "omission", "best_seed", "min_length",
              "gap1_deg", "gap2_deg", "gap3_deg", "norm2_slack", "height_slack",
              "window_slack_deg", "site_distance_slack", "site_contact_slack",
              "contact_contact_slack", "bad_deg_T", "two_bad_residue_deg_T",
              "bad_deg_min_minus_1e-8", "two_bad_residue_deg_min_minus_1e-8"]
    with (ROOT/"cells.tsv").open("w") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        for n in (12, 24):
            for a in range(3):
                path = ROOT/f"best_n{n}_a{a}.json"
                record: Record = json.loads(path.read_text())
                assert (record["n"], record["anchor"]) == (n, a)
                row = replay(record)
                writer.writerow(f"{v:.15g}" if isinstance(v, float) else v for v in row)
    with (ROOT/"starts.tsv").open() as source:
        starts = list(csv.DictReader(source, delimiter="\t"))
    assert len(starts) == 48
    for n in (12, 24):
        for a in range(3):
            rows = [row for row in starts if row["n"] == str(n) and row["anchor"] == str(a)]
            assert sorted(int(row["seed"]) for row in rows) == list(range(8))
            best: Record = json.loads((ROOT/f"best_n{n}_a{a}.json").read_text())
            assert abs(max(float(row["best_min"]) for row in rows)-best["score"]) < 1e-12
    print("Replayed all 6 saved cells; checked 48 start records.")


if __name__ == "__main__":
    main()
