"""Count envelopes by the inherited rigorous tilt test. Cost projections are not proof."""

import sys
from fractions import Fraction as F

from build import OLD
from reuse import BOXES, bounds

sys.path.insert(0, str(OLD))
import cover_check as ck


def grid(k: int, r: F, tilts: list[F], dp: int, dq: int):
    ck.MODE = k
    for b0, b1 in zip(tilts[:-1], tilts[1:], strict=True):
        for p in range(120, 180, dp):
            if ck.excluded((r, r, b0, b1, F(p), F(p + dp), F(240), F(360))):
                continue
            for q in range(240, 360, dq):
                c = (r, r, b0, b1, F(p), F(p + dp), F(q), F(q + dq))
                if not ck.excluded(c):
                    yield c


def cuts(k: int, lower: F, upper: F, dr: F, db: F, step: int):
    bmax = F("24.0949" if k == 5 else "19.4713")
    beta = [F(0)]
    while beta[-1] < bmax:
        beta.append(min(bmax, beta[-1] + db))
    ans = []
    count = 0
    while lower < upper:
        end = min(lower + dr, upper)
        n = sum(1 for _ in grid(k, lower, beta, step, step))
        ans.append([float(lower), float(end), n])
        count += n
        lower = end
    return count, ans


def recost():
    for k, start, goal in ((5, ".314", ".317"), (4, ".31675", ".3208")):
        for dr, db, step in [(".001", "2", 2), (".00075", "1", 2), (".0005", "1", 1)]:
            n, _ans = cuts(k, F(start), F(goal), F(dr), F(db), step)
            print(
                k,
                dr,
                db,
                step,
                n,
                round(35 * n / 86400, 3),
                round(55 * n * 2.5 / 86400, 3),
                flush=True,
            )


def inherited(k: int, old: str, want: str):
    # At fixed new radius the eligible domain only contracts in angles:
    # inclination cap fixed; largest-angle condition gets stricter.
    # Cover entire inherited target slice using extending boxes and no
    # radial holes. Only include boxes containing the slice.
    F0 = F(old)
    F1 = F(want)
    out = []
    for j, (box, t) in enumerate(zip(BOXES, bounds(), strict=True)):
        if F(box[0]) <= F0 <= F(box[1]) and t >= F1:
            out.append((F0, F1, *map(F, box[2:8])))
    ck.R0 = F0
    ck.R1 = F1
    ck.MODE = k
    ck.W = (F(1, 100), F(20), F(20), F(20))
    ck.leaves = ck.cut = 0
    # Allowing the left endpoint in the angular exclusion is safe.
    ok = ck.covered((F0, F1, F(0), F(25), F(120), F(180), F(240), F(360)), out)
    print(k, want, len(out), ok, ck.leaves, ck.cut, flush=True)
    return ok


if __name__ == "__main__":
    if "base" in sys.argv:
        for goal in (".31408", ".31410", ".31415", ".31420"):
            if not inherited(5, ".314", goal):
                break
        for goal in (".3168247", ".31686", ".31690", ".31695"):
            if not inherited(4, ".31675", goal):
                break
    else:
        recost()
