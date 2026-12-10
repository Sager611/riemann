"""Outward rational input for the triangle direction checker."""

# ruff: noqa: D103, INP001, T201
from check import CHAIN, H, best, make_chain, require, verify_extension
from frame_replay import EDGES
from pair_check import CAPS, FANS, S, ceiling, certify_cap, means


def main() -> None:
    points = make_chain(CHAIN, shorten=False)
    require(frozenset((i, i + 1) for i in range(5)) == EDGES, "chain edges changed")
    verify_extension(points, EDGES)
    require(
        tuple(best(x[:3], H) for x in points) == ((0,), (0,), (1,), (1,), (2,), (2,)),
        "chain contact labels changed",
    )
    for p in points:
        print(*(a for x in p[3:] for a in (x * S // 1, ceiling(x * S))))
    data = means(points)
    require(data.keys() == CAPS.keys(), "incorrect mask set")
    print(len(data))
    for mask, (centre, avg) in data.items():
        cap = CAPS[mask] * 1000
        certify_cap(mask, (centre, avg), cap)
        print(mask, cap, *(a for x in centre[3:] for a in (x * S // 1, ceiling(x * S))))
    print(len(FANS))
    for q in FANS:
        print(*q)


if __name__ == "__main__":
    main()
