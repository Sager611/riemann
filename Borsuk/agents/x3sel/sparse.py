"""Full-row sparse selector: the triangle-escape control."""
# ruff: noqa: INP001
from itertools import combinations, product
from sys import stdout

from fans import SCALE, Point, _orbit, require
from packed import touches, options

from adaptive import census
from third import Instance

def sample() -> tuple[Point, ...]:
    """One pole and one opposite bearing in each owner."""
    return (*_orbit((1000, 0, 99_950_000, 0)),
            *_orbit((85_000_000, 0, -50_000_000, 0)))


def replay() -> None:
    """All reserve picks at the poles fail; flipping one frees a pure triangle."""
    ins = Instance.from_points(sample())
    require(all(x == frozenset(range(5)) for x in ins.lists), "actual lists")
    require(ins.owners == (0, 1, 2, 0, 1, 2), "strict owners")
    require(ins.edges == set(combinations(range(3), 2)), "isolated triangle")
    _, opts = options(ins.points, ins.owners, ins.adj)
    for k, fs in enumerate(opts):
        require(all(f.r3 | f.r4 for f in fs), "no all-contact fan")
        require(any(f.r3 == 1 << k for f in fs), "pole can use reserve")
        require(any(f.r3 == 1 << (3+k) for f in fs), "leaf can use reserve")
    for fs in product(*(tuple(f for f in fs if f.r3 | f.r4 == 1 << k)
                        for k, fs in enumerate(opts))):
        require(any(touches(f.r3, g.r3, ins.adj) or touches(f.r4, g.r4, ins.adj)
                    for f, g in combinations(fs, 2)), "three forced reserve poles fail")
    passes = census(ins)
    require(passes["pure"] > 0, "free choices repair")
    stdout.write(f"sparse triangle escape: scale={SCALE}, {dict(passes)}\n")


if __name__ == "__main__":
    replay()
