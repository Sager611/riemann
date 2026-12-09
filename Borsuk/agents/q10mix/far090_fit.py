"""Seeded plane search on R104 far090; exact replay of the returned cut and colouring."""

import json
from argparse import ArgumentParser
from dataclasses import asdict, dataclass
from fractions import Fraction as F
from functools import cmp_to_key
from itertools import permutations
from math import sqrt
from pathlib import Path

import numpy as np
from numpy.typing import NDArray

RAW = Path(__file__).resolve().parents[1] / "rows58/cert/far090.json"
M = 10**12
D = 3 * M * M
Row = tuple[int, ...]
Q3 = tuple[int, int]  # (a + b sqrt(3))/D
FloatArray = NDArray[np.float64]
IndexArray = NDArray[np.intp]
CONTACTS = [
    ["0+0*sqrt3", "0+1/3*sqrt3", *["0+0*sqrt3"] * 3],
    ["-1/2+0*sqrt3", "0+-1/6*sqrt3", *["0+0*sqrt3"] * 3],
    ["1/2+0*sqrt3", "0+-1/6*sqrt3", *["0+0*sqrt3"] * 3],
]


@dataclass(frozen=True)
class Choice:
    quat: Row
    split: int  # -1 peels all quarters; 0..3 peels that quarter only
    cut_at: int  # zero-based interior point defining the cutoff, -1 means zero
    contacts: Row  # exactly two distinct quarters and unused base colour 4


def require(ok: bool, message: str) -> None:
    if not ok:
        raise SystemExit(f"FAIL: {message}")


def points() -> tuple[Row, ...]:
    data = json.loads(RAW.read_text())
    require(
        data["contacts"] == CONTACTS and data["D"] == 5 and data["K"] == 6,
        "R104 contacts/dim/colours",
    )
    records = data["points"]
    require(
        all(type(s) is str for row in records for s in row),
        "exact rational coordinate strings",
    )
    rows = tuple(tuple(F(s) * M for s in row) for row in records)
    require(len(rows) == 855 and len(set(rows)) == 855, "point count")
    require(
        all(len(row) == 5 and all(x.denominator == 1 for x in row) for row in rows),
        "point grid",
    )
    return tuple(tuple(int(x) for x in row) for row in rows)


def sign(a: int) -> int:
    return (a > 0) - (a < 0)


def less(x: Q3, y: Q3) -> bool:
    a, b = y[0] - x[0], y[1] - x[1]
    return (
        (sign(a) or sign(b)) > 0
        if a * b >= 0
        else sign(a) * sign(a * a - 3 * b * b) > 0
    )


def dot(x: Row, y: Row) -> int:
    return sum(a * b for a, b in zip(x, y, strict=True))


def contact_distances(p: Row) -> tuple[Q3, Q3, Q3]:
    x, y = p[:2]
    a = 3 * dot(p, p) + M * M
    return (a, -2 * y * M), (a + 3 * x * M, y * M), (a - 3 * x * M, y * M)


def cmp(x: Q3, y: Q3) -> int:
    return int(less(y, x)) - int(less(x, y))


def as_float(x: Q3) -> float:
    return (x[0] + sqrt(3) * x[1]) / D


def frame(q: Row) -> tuple[Row, Row, Row]:
    w, x, y, z = q
    return (
        (w * w + x * x - y * y - z * z, 2 * (x * y + w * z), 2 * (x * z - w * y)),
        (2 * (x * y - w * z), w * w - x * x + y * y - z * z, 2 * (y * z + w * x)),
        (2 * (x * z + w * y), 2 * (y * z - w * x), w * w - x * x - y * y + z * z),
    )


def check(pts: tuple[Row, ...], choice: Choice) -> None:
    require(len(choice.quat) == 4 and any(choice.quat), "nonzero quaternion")
    require(
        -1 <= choice.split <= 3 and -1 <= choice.cut_at < len(pts), "split/cut indices"
    )
    require(
        len(set(choice.contacts)) == len(choice.contacts) == 3
        and 4 in choice.contacts
        and all(0 <= c <= 4 for c in choice.contacts),
        "contact colours",
    )
    s = dot(choice.quat, choice.quat)
    u, v, n = frame(choice.quat)
    require(
        all(dot(axis, axis) == s * s for axis in (u, v, n))
        and dot(u, v) == dot(u, n) == dot(v, n) == 0,
        "exact frame",
    )
    h = [abs(dot(p[2:], n)) for p in pts]
    cut = h[choice.cut_at] if choice.cut_at >= 0 else 0
    quarters = [int(dot(p[2:], u) < 0) + 2 * int(dot(p[2:], v) < 0) for p in pts]
    labels = [
        5 if hi > cut and choice.split in (-1, q) else q
        for hi, q in zip(h, quarters, strict=True)
    ]
    worst: list[tuple[Q3, tuple[int, int]]] = [((0, 0), (-1, -1)) for _ in range(6)]
    for i, p in enumerate(pts):
        c = labels[i]
        require(3 * dot(p, p) <= M * M, "ball")
        for k, d in enumerate(contact_distances(p)):
            require(less(d, (D, 0)), "contact distance < 1 (no projected move)")
            if choice.contacts[k] == c and less(worst[c][0], d):
                worst[c] = d, (k, i + 3)
        for j in range(i):
            d2 = 3 * sum((a - b) ** 2 for a, b in zip(p, pts[j], strict=True))
            require(d2 <= D, "pair admissibility")
            if c == labels[j] and less(worst[c][0], (d2, 0)):
                worst[c] = (d2, 0), (j + 3, i + 3)

    print(
        f"frame={choice.quat}; split={choice.split}; cutoff={F(cut, M * s)} (point {choice.cut_at}); contacts={choice.contacts}"
    )
    print(
        f"class counts={[labels.count(c) + choice.contacts.count(c) for c in range(6)]}"
    )
    for c, ((a, b), ij) in enumerate(worst, 1):
        print(
            f"colour {c}: lifted diameter²={F(a, D)} + ({F(b, D)})sqrt(3), diameter~{sqrt(as_float((a, b))):.10f}, pair={ij}"
        )
    target = (D * 9801 // 10000, 0)
    beats = all(less(d, target) for d, _ in worst)
    print(f"CERTIFIED: R104 admissible; lifted diameter < 0.99: {beats}.")


def fixed_frame(pts: tuple[Row, ...], quat: Row) -> dict[str, Choice]:
    """Optimize the cutoff and contact placements exactly for one rational frame."""
    u, v, n = frame(quat)
    heights = tuple(abs(dot(p[2:], n)) for p in pts)
    require(
        len(set(heights)) == len(heights) and min(heights) > 0,
        "distinct positive heights for exact cutoff optimization",
    )
    qs = tuple(int(dot(p[2:], u) < 0) + 2 * int(dot(p[2:], v) < 0) for p in pts)
    require(
        all(dot(p[2:], u) and dot(p[2:], v) for p in pts),
        "no quarter ties in exact frame",
    )
    floor = (D * 9801 // 10000, 0)  # separately certified on all frames
    pairs: list[tuple[Q3, int, int]] = []
    near_contacts: list[tuple[Q3, int, int]] = []
    for i, p in enumerate(pts):
        near_contacts.extend(
            (d, k, i) for k, d in enumerate(contact_distances(p)) if not less(d, floor)
        )
        for j in range(i):
            d2 = (3 * sum((a - b) ** 2 for a, b in zip(p, pts[j], strict=True)), 0)
            if not less(d2, floor):
                pairs.append((d2, j, i))
    weights = sorted(
        {floor, *(d for d, _, _ in pairs), *(d for d, _, _ in near_contacts)},
        key=cmp_to_key(cmp),
    )
    assignments = tuple(a for a in permutations(range(5), 3) if 4 in a)

    def find(target: Q3, split: int) -> Choice | None:
        bad = [(i, j) for d, i, j in pairs if less(target, d)]
        eligible = tuple(split in (-1, q) for q in qs)
        cut = max(
            (
                min(heights[i], heights[j])
                for i, j in bad
                if eligible[i] and eligible[j]
            ),
            default=0,
        )
        stay = tuple(not a or h <= cut for a, h in zip(eligible, heights, strict=True))
        if any(qs[i] == qs[j] and stay[i] and stay[j] for i, j in bad):
            return None
        forbidden = {
            (k, qs[i]) for d, k, i in near_contacts if less(target, d) and stay[i]
        }
        for placement in assignments:
            if all((k, c) not in forbidden for k, c in enumerate(placement)):
                return Choice(quat, split, heights.index(cut) if cut else -1, placement)
        return None

    upper: dict[str, tuple[int, Choice]] = {}
    for split in (-1, 0, 1, 2, 3):
        a, b = -1, len(weights) - 1
        while b - a > 1:
            mid = (a + b) // 2
            if find(weights[mid], split) is None:
                a = mid
            else:
                b = mid
        choice = find(weights[b], split)
        if choice is None:
            raise SystemExit("FAIL: no solution even at maximum weight")
        key = "global" if split == -1 else "one"
        if key not in upper or upper[key][0] > b:
            upper[key] = b, choice
    return {key: choice for key, (_, choice) in upper.items()}


class Search:
    def __init__(self, pts: tuple[Row, ...]) -> None:
        p = np.asarray(pts, dtype=np.float64) / M
        self.transverse = p[:, 2:]
        self.contact = np.array(
            [[as_float(d) for d in contact_distances(row)] for row in pts]
        ).T
        ii, jj = np.triu_indices(len(pts), k=1)
        dif = p[ii] - p[jj]
        all_d2 = np.einsum("ij,ij->i", dif, dif)
        relevant = np.flatnonzero(all_d2 >= 0.80)
        order = relevant[np.argsort(-all_d2[relevant])]
        self.neg_d2 = -all_d2[order]
        self.ii, self.jj = ii[order], jj[order]
        self.assignments = tuple(a for a in permutations(range(5), 3) if 4 in a)

    def cut(
        self, heights: FloatArray, quarters: IndexArray, split: int, target: float
    ) -> tuple[int, Row] | None:
        size = int(np.searchsorted(self.neg_d2, -target, side="right"))
        i, j = self.ii[:size], self.jj[:size]
        same = quarters[i] == quarters[j]
        if split != -1:
            if np.any(same & (quarters[i] != split)):
                return None
            i, j = i[same], j[same]
            same = np.ones(len(i), dtype=np.bool_)
        low = float(np.max(np.minimum(heights[i], heights[j]), initial=0.0))
        if np.any(np.maximum(heights[i[same]], heights[j[same]]) <= low):
            return None
        retained = heights <= low
        if split != -1:
            retained |= quarters != split
        forb = self.contact[:, retained] >= target
        qs = quarters[retained]
        free = np.ones((3, 5), dtype=np.bool_)
        for k in range(3):
            free[k, qs[forb[k]]] = False
        for a, b, c in self.assignments:
            if free[0, a] and free[1, b] and free[2, c]:
                cut = int(np.argmin(np.abs(heights - low))) if low > 0.0 else -1
                return cut, (a, b, c)
        return None

    def test(self, quat: Row, best: dict[str, tuple[float, Choice]]) -> None:
        coordinates = self.transverse @ (
            np.asarray(frame(quat), dtype=np.float64).T / dot(quat, quat)
        )
        q = (coordinates[:, 0] < 0).astype(np.intp) + 2 * (
            coordinates[:, 1] < 0
        ).astype(np.intp)
        h = np.abs(coordinates[:, 2])
        for split in (-1, 0, 1, 2, 3):
            key = "global" if split == -1 else "one"
            lo, hi = 0.807, best[key][0] if key in best else 1.0
            found = self.cut(h, q, split, hi)
            if found is None:
                continue
            for _ in range(53):
                mid = (lo + hi) / 2
                if mid in (lo, hi):
                    break
                trial = self.cut(h, q, split, mid)
                if trial is None:
                    lo = mid
                else:
                    hi, found = mid, trial
            if key not in best or hi < best[key][0]:
                best[key] = hi, Choice(quat, split, *found)


def fit(pts: tuple[Row, ...], samples: int) -> dict[str, tuple[float, Choice]]:
    scan = Search(pts)
    best: dict[str, tuple[float, Choice]] = {}
    rng = np.random.default_rng(105)
    for q in rng.normal(size=(samples, 4)):
        scan.test(tuple(int(v) for v in np.rint(10**6 * q / np.linalg.norm(q))), best)
    for key in tuple(best):
        for width in (0.035, 0.012, 0.004):
            centre = np.asarray(best[key][1].quat, dtype=np.float64) / 10**6
            for q in centre + rng.normal(scale=width, size=(64, 4)):
                scan.test(
                    tuple(int(v) for v in np.rint(10**6 * q / np.linalg.norm(q))), best
                )
    return best


def main() -> None:
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--samples", type=int, default=2048)
    parser.add_argument("--write", type=Path)
    parser.add_argument("--check", type=Path)
    parser.add_argument(
        "--fix-frame",
        action="store_true",
        help="optimize the cut exactly on the recorded pilot frame",
    )
    parser.add_argument("--rows", type=Path, help="write exact rows for far090_cover.c")
    args = parser.parse_args()
    pts = points()
    rows_path: Path | None = args.rows
    if rows_path is not None:
        require(
            all(less(d, (D, 0)) for p in pts for d in contact_distances(p)),
            "all contact-to-interior distances strictly below 1",
        )
        rows_path.write_text("".join(" ".join(map(str, row)) + "\n" for row in pts))
        print("CERTIFIED: 855 exact rows; no contact-neighbour moves in any frame.")
        return
    cert: Path | None = args.check
    if cert is not None:
        data = json.loads(cert.read_text())
        require(
            isinstance(data, dict) and set(data) == {"global", "one"},
            "two exact choices",
        )
        for key, item in data.items():
            q, split, cut, contacts = (
                item["quat"],
                item["split"],
                item["cut_at"],
                item["contacts"],
            )
            require(
                all(type(v) is int for v in (*q, split, cut, *contacts)),
                "all choice fields are integers",
            )
            require((split == -1) == (key == "global"), "choice mode")
            print(key)
            check(pts, Choice(tuple(q), split, cut, tuple(contacts)))
        return
    if args.fix_frame:
        best = fixed_frame(pts, (-27009, 531720, 846185, -22719))
    else:
        samples: int = args.samples
        require(samples > 0, "positive sample count")
        pilot = fit(pts, samples)
        best = {key: choice for key, (_, choice) in pilot.items()}
    require(bool(best), "at least one choice")
    out = {key: asdict(choice) for key, choice in best.items()}
    for key, choice in best.items():
        print(key)
        check(pts, choice)
    path: Path | None = args.write
    if path is not None:
        path.write_text(json.dumps(out, indent=2) + "\n")


if __name__ == "__main__":
    main()
