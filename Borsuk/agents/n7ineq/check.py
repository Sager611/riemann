"""Exact weighted cap-budget replay on the free 441-cut assignment."""

# ruff: noqa: INP001
import sys
from itertools import combinations
from pathlib import Path

SOURCE = Path(__file__).resolve().parents[1] / "n7M"
sys.path.insert(0, str(SOURCE))
from check_restricted import Ray, dot, load, neg  # noqa: E402

MASKS = (3, 5, 25, 81, 49)
PROBE = (-100000000, 24428128, 6733079, 44728865, -26175269, 7155663, 43129534)
BOUND = 30


def hits(q: Ray, r: Ray) -> bool:
    """Test inclusion in the open cap of the negative mandatory ray."""
    d = -dot(q, r)
    return d > 0 and (625 * d) ** 2 > 433**2 * dot(q, q) * dot(r, r)


def main() -> None:
    """Check the exact probe; --opposite must reject."""
    rows = load(SOURCE / "joint_free_skeleton_orbit.json", {2, 3, 4, 5}, {2, 3})
    boolean = {mask: ray for ray, mask in rows[:126]}
    radial = {mask: ray for ray, mask in rows[126:]}
    base = [(boolean[mask], mask) for mask in MASKS[:-1]] + [(radial[49], 49)]
    q = neg(PROBE) if sys.argv[1:] == ["--opposite"] else PROBE
    if sum(q) != 0 or not any(q):
        sys.exit("probe must be nonzero and in H")
    base_hits = [mask for ray, mask in base if hits(q, ray)]
    union_masks = [a | b for a, b in combinations(MASKS, 2)]
    folds = [mask for mask in union_masks if hits(q, boolean[mask])]
    lhs = 6 * len(base_hits) + len(folds)
    if tuple(base_hits) != MASKS or folds != [25 | 49] or lhs <= BOUND:
        sys.exit("expected five base hits and only the 25|49 fold")
    sys.stdout.write(f"base={base_hits}; fold={folds}; budget {lhs} > {BOUND}\n")


if __name__ == "__main__":
    main()
