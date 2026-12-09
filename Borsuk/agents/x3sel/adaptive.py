"""Exact all-pattern checks, including all reserve orders and halves."""

# ruff: noqa: INP001
from argparse import ArgumentParser
from collections import Counter
from sys import stdout

from fans import require
from loans import loan_signs
from packed import (
    PIN_FOUR,
    Triple,
    colours,
    fixture,
    options,
    ray,
    triangles,
    turn,
    wedge,
)
from third import PATCH, Instance, _prescribed, _profile, parity_points


def pure_axis(ins: Instance) -> bool:
    """Test a common b-only proper partition into three 120-degree sectors."""
    bearings = tuple(ray(*x[2:]) for x in ins.points)
    for e in sorted(set(bearings)):
        a, b, c = e, turn(e, 2), turn(e, 4)
        labels = tuple(
            next(
                i
                for i, (lo, hi) in enumerate(((a, b), (b, c), (c, a)))
                if wedge(x, lo, hi)
            )
            for x in bearings
        )
        if all(labels[x] != labels[y] for x, y in ins.edges):
            # Direct wedge check; here each sector of the whole patch is independent.
            return True
    return not bearings


def census(ins: Instance) -> Counter[str]:
    """Exhaust all geometric masks, validating each proper colouring produced."""
    _, opts = options(ins.points, ins.owners, ins.adj)
    tally: Counter[str] = Counter()
    for fs in triangles(opts, ins.adj):
        tally["reserve-compatible"] += 1
        signs = loan_signs(fs, ins.owners, ins.adj, ins.lists)
        if signs is None:
            continue
        cs = colours(fs, ins.owners, signs)
        require(
            all(c in li for c, li in zip(cs, ins.lists, strict=True)), "actual lists",
        )
        require(all(cs[x] != cs[y] for x, y in ins.edges), "proper extension")
        tally["extensions"] += 1
        if not any(f.active for f in fs):
            tally["pure"] += 1
    return tally


def first_extension(ins: Instance) -> Triple | None:
    """Find any independent-axis extension; None means all masks failed."""
    _, opts = options(ins.points, ins.owners, ins.adj)
    return next(
        (
            fs
            for fs in triangles(opts, ins.adj)
            if loan_signs(fs, ins.owners, ins.adj, ins.lists) is not None
        ),
        None,
    )


def _fixtures(*, mutate: bool) -> None:
    small = (
        ("fixed orders", PATCH),
        ("fixed sectors", parity_points()),
        ("packed pins", PIN_FOUR),
    )
    if mutate:
        # Restrict the first two contact starts/orders, holding every other input fixed.
        for name, pts in small[:2]:
            ins = Instance.from_points(pts)
            require(_profile(ins, _prescribed(ins)) == (2, 0), "frozen mutation")
            require(first_extension(ins) is not None, "unfrozen positive control")
            stdout.write(f"{name}: freezing kills the third window\n")
        return
    instances = (*small, ("tube", fixture()))
    for name, pts in instances:
        ins = Instance.from_points(pts)
        stats = census(ins)
        common = pure_axis(ins)
        require(stats["pure"] > 0, "expected all-pattern positive control")
        require(common == (name != "tube"), "whole-patch common axis test")
        stdout.write(f"{name}: {dict(stats)}; common pure axis={common}\n")


def _main() -> None:
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--mutate", action="store_true", help="freeze first sectors")
    _fixtures(mutate=parser.parse_args().mutate)


if __name__ == "__main__":
    _main()
