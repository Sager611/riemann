"""Exact strict cap hits on the 451-cut assignment, with a sign negative control."""

# ruff: noqa: INP001
import sys
from collections.abc import Iterable
from hashlib import sha256
from json import loads
from pathlib import Path
from typing import Final, Literal, TypedDict

Ray = tuple[int, ...]
Cap = tuple[Literal["z", "w"], int]
Cut = tuple[Cap, ...]


class Table(TypedDict):
    """Integer axes, Boolean rays and positive radial coefficients."""

    axes: list[list[int]]
    z: dict[str, list[int]]
    w: dict[str, list[int]]


N: Final = 7
FULL: Final = (1 << N) - 1
NUM: Final = 3469  # 433/625 + 1/1000
DEN: Final = 5000
HASH: Final = "54600326f0dc7f407b746a0edb2a694c9db2473e02d8b48dfaf9f2c5b425498e"
WITNESSES: Final[tuple[tuple[Cut, Ray], ...]] = (
    (
        (("z", 3), ("z", 5), ("z", 81), ("w", 57)),
        (-5989, 1218, 763, 1859, -1179, 1054, 2274),
    ),
    (
        (("z", 19), ("z", 21), ("z", 25), ("w", 49), ("z", 81)),
        (-4507, 1073, 1191, 2934, -3543, 912, 1940),
    ),
    (
        (("z", 3), ("z", 21), ("z", 57), ("z", 81)),
        (-5996, 1066, 1505, 1655, -1182, 922, 2030),
    ),
)


def dot(a: Ray, b: Ray) -> int:
    """Integer dot product, rejecting mismatched lengths."""
    return sum(x * y for x, y in zip(a, b, strict=True))


def checked_ray(r: Ray) -> Ray:
    """Reject zero rays and anything outside the sum-zero space."""
    if len(r) != N or any(type(t) is not int for t in r) or sum(r) != 0 or not any(r):
        sys.exit("invalid ray")
    return r


def outward(data: Table, cap: Cap) -> Ray:
    """Raw outward cap centre; a cap omitting A is opposite its mandatory ray."""
    kind, mask = cap
    if not 0 < mask < FULL:
        sys.exit("invalid mask")
    key = str(mask)
    if kind == "z":
        if key in data["z"]:
            return checked_ray(tuple(-v for v in data["z"][key]))
        return checked_ray(tuple(data["z"][str(FULL ^ mask)]))
    ids = [i for i in range(N) if mask & (1 << i)]
    weights = data["w"][key]
    if len(weights) != len(ids) or any(type(w) is not int or w <= 0 for w in weights):
        sys.exit("invalid radial coefficients")
    axes = [checked_ray(tuple(data["axes"][i])) for i in ids]
    return checked_ray(tuple(
        -sum(w * a[j] for w, a in zip(weights, axes, strict=True)) for j in range(N)
    ))


def union(masks: Iterable[int]) -> int:
    """Bitwise union of omitted labels."""
    ans = 0
    for m in masks:
        ans |= m
    return ans


def verify(data: Table, cut: Cut, probe: Ray) -> None:
    """Replay mask minimality and strict signed cap hits without square roots."""
    q = checked_ray(probe)
    masks = tuple(m for _, m in cut)
    if union(masks) != FULL or any(
        union(masks[:i] + masks[i + 1:]) == FULL for i in range(len(masks))
    ):
        sys.exit("not an inclusion-minimal forbidden cut")
    for cap in cut:
        r = outward(data, cap)
        d = dot(q, r)
        if d <= 0 or (DEN * d)**2 <= NUM**2 * dot(q, q) * dot(r, r):
            sys.exit(f"probe misses {cap} at {NUM}/{DEN}")
    sys.stdout.write(f"{cut}: all {len(cut)} hits at {NUM}/{DEN}\n")


def main() -> None:
    """Check the pinned input; --opposite must fail on the first cut."""
    args = sys.argv[1:]
    if args not in ([], ["--opposite"]):
        sys.exit("usage: check_cuts.py [--opposite]")
    raw = (Path(__file__).resolve().parents[1] / "n7ineq" / "strong.json").read_bytes()
    if sha256(raw).hexdigest() != HASH:
        sys.exit("wrong assignment")
    data: Table = loads(raw)
    for cut, q in WITNESSES:
        verify(data, cut, tuple(-t for t in q) if args else q)


if __name__ == "__main__":
    main()
