"""Exact trial certificates and relabelling controls for (M)."""

# ruff: noqa: INP001
import argparse
import sys
from collections import Counter
from fractions import Fraction
from functools import reduce
from itertools import combinations
from math import sqrt
from operator import or_
from pathlib import Path
from typing import Final

from families import (
    FULL,
    LABELS,
    ROOT_CUTS,
    TRIANGLES,
    TRIPLE,
    Cut,
    private_triples,
    triangle,
)
from replay import use_local_library

# isort: split
from check_coupled import PERMS, Coverage, mask_map
from check_restricted import dot
from cut_family import FIVE, FOUR, in_five_fold, private_bits
from verify_family import Replay, below

TARGET: Final = Fraction(433, 625)
STRICT: Final = Fraction(346399, 500000)
ROBUST: Final = Fraction(1, 1000)
BLOCK: Final = (7, 11, 112)
PRIVATE_COUNT: Final = 2036
FRONTIER: Final[Cut] = (("z", 124), ("z", 14), ("z", 61))
FRONTIER_PRIVATE: Final = 67
Ray = tuple[int, ...]
FRONTIER_PROBE: Final[Ray] = (
    1329390, 1362174, -1641966, -1284594, -223834, -291193, 750023,
)


def ids_for(r: Replay, cut: Cut) -> tuple[int, ...]:
    """Translate omitted-mask cap names into sorted verifier indices."""
    return tuple(sorted(r.keys.index(t) for t in cut))


def strict_hit(r: Replay, ids: tuple[int, ...], q: Ray, c: Fraction) -> bool:
    """Check a nonzero sum-zero integer probe by signed squared comparisons."""
    return len(q) == len(LABELS) and any(q) and sum(q) == 0 and all(
        not below(dot(q, r.rays[j]), dot(q, q) * r.norms[j], c) for j in ids
    )


def probe(r: Replay, ids: tuple[int, ...]) -> Ray | None:
    """Propose a probe, but return it only on an exact strict common hit."""
    p = r.propose(ids)
    if not p:
        return None
    xyz = tuple(round(sum(w * r.rays[j][i] / sqrt(r.norms[j])
                          for j, w in zip(ids, p, strict=True)))
                for i in range(len(LABELS) - 1))
    q = (*xyz, -sum(xyz))
    return q if strict_hit(r, ids, q, r.t) else None


def flags_for(bad: set[int]) -> dict[int, int]:
    """For each triangle, mark relabellings that take it outside the safe set."""
    maps = tuple(mask_map(p) for p in PERMS)
    return {t: sum(1 << j for j, m in enumerate(maps) if m[t] in bad)
            for t in TRIANGLES}


def label_control(path: Path) -> None:
    """Find a small simultaneous constraint on all relabellings of one table."""
    r = Replay(path, TARGET, "full")
    bad: set[int] = set()
    robust: set[int] = set()
    for t in TRIANGLES:
        ids = ids_for(r, triangle(t))
        if r.prune(ids):
            continue
        q = probe(r, ids)
        if q is None:
            sys.exit(f"unverified triangle {t}; cell not classified")
        bad.add(t)
        if strict_hit(r, ids, q, TARGET + ROBUST):
            robust.add(t)
    flags = flags_for(bad)
    count = len(PERMS)
    all_bits = (1 << count) - 1
    if any((flags[a] | flags[b]) == all_bits for a, b in combinations(TRIANGLES, 2)):
        sys.exit("unexpected two-cut obstruction")
    cover = next((pack for pack in combinations(TRIANGLES, 3)
                  if (flags[pack[0]] | flags[pack[1]] | flags[pack[2]]) == all_bits),
                 None)
    if cover != BLOCK:
        sys.exit(f"expected relabelling blocker {BLOCK}, got {cover}")
    robust_flags = flags_for(robust)
    left = count - reduce(or_, (robust_flags[t] for t in BLOCK)).bit_count()
    missing = sorted(set(TRIANGLES) - robust)
    sys.stdout.write(f"{len(bad)} strict triangle failures; "
                     f"good: {sorted(set(TRIANGLES) - bad)}\n"
                     f"first 3-triangle cover of relabellings: {cover}; "
                     f"{len(robust)} hits at c+{ROBUST}, {left} robust escapes\n"
                     f"not certified as hits at c+{ROBUST}: {missing}\n")
    if left:
        sys.exit("the enlarged-radius relabelled exclusion was not certified")


def private_family(mask: int) -> tuple[Cut, ...]:
    """Fail closed on a short, repeated or misclassified generated inventory."""
    cuts = private_triples(mask)
    distinct = {frozenset(cut) for cut in cuts}
    if len(cuts) != PRIVATE_COUNT or len(distinct) != PRIVATE_COUNT:
        sys.exit("wrong private-triple count")
    for cut in cuts:
        if len(cut) != TRIPLE or private_bits([m for _, m in cut]) != mask:
            sys.exit("wrong private-triple profile")
    return cuts


def enlarged(path: Path, c: Fraction, extra: tuple[Cut, ...]) -> None:
    """Collect every unverified full cut, rejecting any in the required scope."""
    r = Coverage(path, c, "full")
    for cut in extra:
        union = 0
        masks = [m for _, m in cut]
        for m in masks:
            union |= m
        if union != FULL or not all(m & private_bits(masks) for m in masks):
            sys.exit(f"not a minimal full cut: {cut}")
        ids_for(r, cut)
    bad = r.collect()
    extra_set = {frozenset(cut) for cut in extra}
    for bad_cut in bad:
        masks = [m for _, m in bad_cut]
        if (bad_cut in extra_set or len(bad_cut) >= FIVE
                or in_five_fold(len(bad_cut), private_bits(masks).bit_count())):
            r.failure(ids_for(r, tuple(bad_cut)))
    sys.stdout.write(f"certified enlarged + {len(extra_set)} extras at {c}; "
                     f"full scan: {r.prefixes} prefixes, {r.pruned} hull prunes, "
                     f"unverified by size {sorted(Counter(map(len, bad)).items())}\n")


def transport(path: Path, c: Fraction) -> None:
    """Count exact simultaneous triangle releases by relabelling a base pass."""
    enlarged(path, c, ())
    r = Replay(path, c, "full")
    bad = {t for t in TRIANGLES if not r.prune(ids_for(r, triangle(t)))}
    flags = flags_for(bad)
    count = len(PERMS)
    for k in (TRIPLE, FOUR):
        left, pack = min(
            (count - reduce(or_, (flags[t] for t in ts)).bit_count(), ts)
            for ts in combinations(TRIANGLES, k)
        )
        sys.stdout.write(f"{k} triangles at {c}: at least {left} certified "
                         f"relabellings for every pack; worst {pack}\n")
        if not left:
            target = Replay(path, TARGET, "full")
            strict = {t for t in TRIANGLES
                      if probe(target, ids_for(target, triangle(t))) is not None}
            exact = flags_for(strict)
            misses = count - reduce(or_, (exact[t] for t in pack)).bit_count()
            sys.stdout.write(f"{pack}: {misses} not excluded by strict target probes\n")
            break


def frontier(path: Path, *, opposite: bool) -> None:
    """Verify the pinned full-scope failure at the actual target."""
    r = Replay(path, TARGET, "full")
    q = tuple(-x for x in FRONTIER_PROBE) if opposite else FRONTIER_PROBE
    masks = [m for _, m in FRONTIER]
    if private_bits(masks) != FRONTIER_PRIVATE or not all(
        m & FRONTIER_PRIVATE for m in masks
    ):
        sys.exit("unexpected frontier private set")
    if masks[0] | masks[1] | masks[2] != FULL or not strict_hit(
        r, ids_for(r, FRONTIER), q, TARGET,
    ):
        sys.exit("no strict common hit on the pinned triple")
    sys.stdout.write(f"strict full-scope hit at {TARGET}: {FRONTIER}, Q={q}\n")


def main() -> None:
    """Run exact certificate checks or the relabelling control."""
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("path", type=Path)
    p.add_argument("--c", type=Fraction, default=STRICT)
    p.add_argument("--labels", action="store_true")
    p.add_argument("--transport", action="store_true")
    p.add_argument("--triangle", type=int, action="append", default=[])
    p.add_argument("--private", type=int, action="append", default=[])
    p.add_argument("--frontier", action="store_true")
    p.add_argument("--opposite", action="store_true")
    args = p.parse_args()
    if not 0 < args.c < 1:
        sys.exit("need 0<c<1")
    use_local_library()
    if args.labels:
        label_control(args.path)
    elif args.transport:
        transport(args.path, args.c)
    elif args.frontier:
        frontier(args.path, opposite=args.opposite)
    else:
        extra = (*ROOT_CUTS, *(triangle(t) for t in args.triangle),
                 *(cut for m in args.private for cut in private_family(m)))
        enlarged(args.path, args.c, extra)


if __name__ == "__main__":
    main()
