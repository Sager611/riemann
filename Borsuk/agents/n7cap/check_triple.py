"""Replay rank-six pairwise feasibility and one strict triple palette conflict."""

from itertools import combinations
from json import loads
from pathlib import Path
from sys import argv, stdout

Ray = tuple[int, ...]
N_LABELS = 7
ALL = (1 << N_LABELS) - 1
HALF = 3
C_NUM, C_DEN = 433, 625
MASKS = (3, 17, 18)
POINT = (1, 1, -1, -1, 1, -1, 0)


def dot(a: Ray, b: Ray) -> int:
    """Take the exact inner product."""
    return sum(x * y for x, y in zip(a, b, strict=True))


def geq(a: Ray, b: Ray, num: int, den: int) -> bool:
    """Compare the normalized inner product with num/den, for den > 0."""
    ab = dot(a, b)
    if (ab < 0) != (num < 0):
        return ab >= 0
    left = (den * ab) ** 2
    right = num**2 * dot(a, a) * dot(b, b)
    return left <= right if num < 0 else left >= right


def replay(point: Ray) -> tuple[int, ...]:
    """Check every pair and return the exact signed-square triple slacks."""
    path = Path(__file__).resolve().parents[1] / "n7snap" / "boolean063.json"
    raw: dict[str, list[int]] = loads(path.read_text(encoding="ascii"))
    if not isinstance(raw, dict) or any(
        not isinstance(row, list)
        or len(row) != N_LABELS
        or any(type(x) is not int for x in row)
        or sum(row) != 0
        or not any(row)
        for row in raw.values()
    ):
        msg = "invalid integer rays"
        raise ValueError(msg)
    rays = {int(k): tuple(row) for k, row in raw.items()}
    domain = {i for i in range(1, ALL) if i.bit_count() <= HALF}
    if len(rays) != len(raw) or set(rays) != domain:
        msg = "invalid mask domain"
        raise ValueError(msg)
    full = rays | {ALL ^ i: tuple(-x for x in ray) for i, ray in rays.items()}
    for (i, a), (j, b) in combinations(full.items(), 2):
        ok = (
            geq(a, b, -C_NUM, C_DEN)
            if i & j
            else geq(a, tuple(-x for x in b), C_DEN**2 - 2 * C_NUM**2, C_DEN**2)
        )
        if not ok:
            msg = f"pair check failed at {i}, {j}"
            raise ValueError(msg)
    a_mask, b_mask, c_mask = MASKS
    pairwise_overlap = all(a & b for a, b in combinations(MASKS, 2))
    if (
        len(point) != N_LABELS
        or sum(point) != 0
        or not any(point)
        or a_mask & b_mask & c_mask
        or not pairwise_overlap
    ):
        msg = "invalid point or palette triple"
        raise ValueError(msg)
    bound = C_NUM**2 * dot(point, point)
    slacks = tuple(
        (C_DEN * dot(point, ray)) ** 2 - bound * dot(ray, ray)
        for ray in (rays[i] for i in MASKS)
    )
    if min(slacks) <= 0 or any(dot(point, rays[i]) <= 0 for i in MASKS):
        msg = "probe is not inside all three open caps"
        raise ValueError(msg)
    return slacks


if __name__ == "__main__":
    probe = tuple(map(int, argv[1:])) if argv[1:] else POINT
    slacks = replay(probe)
    stdout.write(f"VERIFIED 7875 pairs; incompatible triple {MASKS}\n{slacks}\n")
