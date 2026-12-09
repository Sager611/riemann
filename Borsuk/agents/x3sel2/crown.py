"""Exact upper-endpoint fourth-vertex pilot and its switching control."""

# ruff: noqa: INP001
from argparse import ArgumentParser
from fractions import Fraction as Q
from sys import stdout

from fans import Point, _orbit, require
from loans import loan_signs
from packed import colours, options, triangles
from third import Instance

CONTACT_COLOURS = 3


def sample() -> tuple[Point, ...]:
    """Seven crowns, three poles; keep a fourth patch vertex at owner 0 only."""
    crowns = tuple(
        _orbit((86_600_000, 0, a, b))
        for a, b in ((-49_950_000, 0), (0, -49_950_000), (49_950_000, 49_950_000))
    )
    return (
        *_orbit((1_000, 0, 99_990_000, 0)),
        *(
            q[j]
            for i, q in enumerate(crowns)
            for j in range(3)
            if (i, j) not in {(0, 1), (0, 2)}
        ),
    )


def constants() -> None:
    """Replay every rounded inequality in the fibre argument as rationals."""
    t, tau = Q(999, 1000), Q(1, 10_000)
    require((1 - t * t + 2 * (1 + t) * tau) < (Q(1, 4) - tau) / 100, "angular loss")
    low, high = Q(157, 50), Q(22, 7)
    require(1 - (55 * high / 360) ** 2 / 2 > Q(22, 25), "cosine for same sector")
    require(Q(7, 4) ** 2 > Q(3), "sqrt upper bound")
    require(Q(7, 4) * (1 + 2 * tau) / (2 * Q(22, 25)) + 2 * tau < t, "sector diameter")

    def sin_lower(d: int) -> Q:
        return d * low / 360 - (d * high / 360) ** 3 / 6

    for q, gamma in ((55, 57), (24, 27)):
        require(
            2 * sin_lower(q + gamma) * sin_lower(gamma - q) > Q(1, 50),
            "cosine drop",
        )


def replay(*, mutate: bool) -> None:
    """Test all first-pattern pairs and all legal third completions."""
    constants()
    ins = Instance.from_points(sample())
    require(tuple(ins.owners.count(i) for i in range(3)) == (4, 3, 3), "multiplicity")
    require(all(li == set(range(5)) for li in ins.lists), "actual lists full")
    require(ins.edges.issuperset({(0, 1), (0, 2), (1, 2)}), "pole triangle")
    _, opts = options(ins.points, ins.owners, ins.adj)
    reserve_count = wins = pure = 0
    repair: tuple[int, ...] | None = None
    for fs in triangles(opts, ins.adj):
        reserve_count += 1
        signs = loan_signs(fs, ins.owners, ins.adj, ins.lists)
        if signs is None:
            continue
        cs = colours(fs, ins.owners, signs)
        require(all(c in li for c, li in zip(cs, ins.lists, strict=True)), "lists")
        require(all(cs[a] != cs[b] for a, b in ins.edges), "edge check")
        wins += 1
        if not any(f.active for f in fs):
            pure += 1
            if not mutate or all(c >= CONTACT_COLOURS for c in cs[:3]):
                repair = cs
    require(repair is not None, "no pure repair with required pole policy")
    stdout.write(f"{reserve_count=}, {wins=}, {pure=}, {repair=}\n")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument(
        "--mutate",
        action="store_true",
        help="force all three poles into reserves",
    )
    replay(mutate=parser.parse_args().mutate)
