"""Generate rectangular tasks, discard only proved exclusions/coverage, split stubborn cases."""

from __future__ import annotations

import contextlib
import io
from collections.abc import Iterator
from typing import NamedTuple

from pilot import BOXES, mid
from region import SLICES, Box, U, ck, exact, geometry, setup, show


class Job(NamedTuple):
    box: Box
    depth: int = 0
    seed: int = -1


class Try(NamedTuple):
    n: int
    seed: int
    mode: str


def roots(sid: int) -> Iterator[Box]:
    _, mode, lo, hi = SLICES[sid]
    beta = [i * U for i in range(0, 19, 2)] + [19471300000]
    if mode == 5:
        beta.extend([20570000000, 21500000000, 22500000000, 23500000000, 24094900000])
    # Explicit upper tilt, angle-order and largest-gap exclusions cover the omitted tails.
    for b0, b1 in zip(beta[:-1], beta[1:], strict=True):
        for p in range(120, 180, 4):
            for q in range(max(240, ((180 + p // 2) - 1) // 4 * 4), min(360, 2 * (p + 4) + 1), 4):
                yield (lo, hi, b0, b1, p * U, (p + 4) * U, q * U, (q + 4) * U)


def intersects(b: Box, c: Box) -> bool:
    return all(b[i] < c[i + 1] and c[i] < b[i + 1] for i in (0, 2, 4, 6))


def contains(b: Box, c: Box) -> bool:
    return all(b[i] <= c[i] and c[i + 1] <= b[i + 1] for i in range(0, len(b), 2))


def parts(b: Box, j: int, cut: int) -> tuple[Box, Box]:
    assert b[j] < cut < b[j + 1]
    return b[: j + 1] + (cut,) + b[j + 2 :], b[:j] + (cut,) + b[j + 1 :]


def split(b: Box) -> tuple[Box, Box]:
    scale = (720000, 1100000000, 1900000000, 1900000000)
    j = 2 * max(range(4), key=lambda a: (b[2 * a + 1] - b[2 * a]) / scale[a])
    left, right = parts(b, j, (b[j] + b[j + 1]) // 2)
    if j < 4:
        return left, right
    d = min(15000000, (b[j + 1] - b[j]) // 40)
    return left[: j + 1] + (left[j + 1] + d,) + left[j + 2 :], right[:j] + (right[j] - d,) + right[
        j + 1 :
    ]


def trimmed(b: Box) -> Box | None:
    # Necessary linear inequalities p>=q-p>=360-q; retain a small boundary buffer.
    lo, hi, b0, b1, p0, p1, q0, q1 = b
    p0 = max(p0, q0 // 2)
    p1 = min(p1, 2 * q1 - 360 * U)
    q0 = max(q0, (360 * U + p0) // 2)
    q1 = min(q1, 2 * p1)
    if p0 > p1 or q0 > q1:
        return None
    if p1 - p0 < 1000000 or q1 - q0 < 1000000:
        return b
    c = (lo, hi, b0, b1, p0, p1, q0, q1)
    # Avoid certifying exact sides with no overlap into neighbouring tiles.
    return tuple(
        max(b[i], v - 18000000) if i % 2 == 0 else min(b[i], v + 18000000) for i, v in enumerate(c)
    )


def eligible(job: Job, base: list[Box], union: bool = False) -> Job | None:
    b = trimmed(job.box)
    if b is None or ck.excluded(exact(b)):
        return None
    related = [v for v in base if intersects(v, b)]
    if any(contains(v, b) for v in related):
        return None
    if union and related:
        with contextlib.redirect_stdout(io.StringIO()):
            if ck.covered(exact(b), [exact(v) for v in related]):
                return None
    # If existing boxes already cover the bottom half, only retry the upper portion.
    bottom = max([b[0]] + [v[1] for v in related if v[0] <= b[0] and contains(v[2:], b[2:])])
    if bottom >= b[1]:
        return None
    if bottom > b[0]:
        b = (max(b[0], bottom - 100), *b[1:])
    if job.depth == 0:
        b = (
            *b[:4],
            max(120 * U, b[4] - 20000000),
            min(180 * U, b[5] + 20000000),
            max(240 * U, b[6] - 20000000),
            min(360 * U, b[7] + 20000000),
        )
    geometry(b)
    return Job(b, job.depth, job.seed)


def first(sid: int, base: list[Box]) -> list[Job]:
    setup(SLICES[sid][1])
    out = []
    for box in roots(sid):
        job = eligible(Job(box), base, True)
        if job is not None:
            out.append(job)
    return sorted(set(out), key=lambda j: (-j.box[3], -j.box[5], -j.box[7]))


CENTRES = [mid(b) for b in BOXES]


def attempts(job: Job) -> list[Try]:
    b, depth, parent = job
    r, h, p, q = mid(show(b))

    def score(i: int) -> float:
        x, t, u, v = CENTRES[i]
        return (max(r - x, 0) * 520) ** 2 + 1.5 * (t - h) ** 2 + (u - p) ** 2 + 0.65 * (v - q) ** 2

    near = sorted(range(len(BOXES)), key=score)
    # Preserve the best parent and favour seeds near successful high-tilt pilots.
    choices = [] if parent < 0 else [parent]
    if h >= 23 and p <= 123 and q <= 244:
        choices.extend([828, 451])
    if 19.5 <= h <= 21.5 and p >= 140 and q >= 280:
        choices.append(442)
    if 15 < h < 17.5 and p >= 132 and q >= 265:
        choices.append(1003)
    if 18.5 < h < 19.6 and p < 122 and q < 243:
        choices.extend([1161, 1019])
    choices = list(dict.fromkeys(choices + near[:26]))
    n = 6 if r < 0.316 and h < 14 and BOXES[choices[0]][8] == "6" else 8
    fine = r > 0.3182 and h > 10
    start = "p" if fine and depth >= 3 else "g"
    tries = [Try(n, choices[0], start)]
    if depth < 2:
        return tries
    tries.append(Try(8, choices[1], "g"))
    if depth >= 4:
        tries.append(Try(8, choices[0], "p" if start == "g" else "g"))
    if depth >= 6:
        tries.extend(Try(8, i, "p") for i in choices[1:3])
    if depth >= 9:
        tries.extend(Try(8, i, "g") for i in choices[2:6])
        tries.extend(Try(8, i, "x") for i in choices[:2])
    if depth >= 12:
        tries.extend(Try(8, i, "p") for i in choices[3:9])
        tries.append(Try(10, choices[0], "p"))
    return list(dict.fromkeys(tries))


if __name__ == "__main__":
    from region import legacy

    for s in range(len(SLICES)):
        rows = first(s, legacy())
        print(SLICES[s][0], len(rows), rows[0], attempts(rows[0]), flush=True)
