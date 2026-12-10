"""Certify small simultaneous pair-and-cut subsystems by label transport."""

# ruff: noqa: INP001
import argparse
import sys
from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations
from math import factorial
from typing import Final

from cut_family import ALL, FIVE, FOUR, N, Profile, in_five_fold, orbit_rows, translate
from verify_family import CAPS, ROOT, Replay
from verify_strong import folded

Cap = tuple[str, int]
Cut = frozenset[Cap]
STRICT: Final = Fraction(692799, 10**6)
TARGET6: Final = Fraction(346399, 500000)
PERMS: Final = tuple(permutations(1 << i for i in range(N)))


class Coverage(Replay):
    """Record every unverified final cut, without declaring a full pass."""

    bad: set[Cut]

    def unresolved(self, ids: tuple[int, ...]) -> None:
        """Treat every unverified cut as potentially forbidden."""
        cut = frozenset(self.keys[i] for i in ids)
        if len(cut) != len(ids) or cut in self.bad:
            sys.exit("invalid cut enumeration")
        self.bad.add(cut)

    def collect(self) -> set[Cut]:
        """Start with an exact pass of the baseline, then separate all folds."""
        self.bad = set()
        self.verify_selected()
        self.check_dfs((), 0, set(range(CAPS)))
        return self.bad


def profile(cut: Cut) -> Profile:
    """Canonical typed incidence profile."""
    rows = sorted(cut)
    cols = tuple(sum(1 << i for i, (_, m) in enumerate(rows) if m & (1 << j))
                 for j in range(N))
    types = sum(1 << i for i, (kind, _) in enumerate(rows) if kind == "w")
    return min((tuple(sorted(translate(a, p) for a in cols)), translate(types, p))
               for p in permutations(1 << i for i in range(len(rows))))


def mask_map(p: tuple[int, ...]) -> list[int]:
    """All seven-bit mask images under one label permutation."""
    images = [0] * (ALL + 1)
    for m in range(1, ALL + 1):
        bit = m & -m
        images[m] = images[m ^ bit] | p[bit.bit_length() - 1]
    return images


def rename(cut: Cut, images: list[int]) -> Cut:
    """Apply a label map; keep each cap's type."""
    return frozenset((t, images[m]) for t, m in cut)


def admissible(bad: set[Cut]) -> tuple[tuple[int, ...], ...]:
    """Keep the relabellings whose anchored ten cuts are all certified."""
    anchors = [frozenset(c) for c in folded()]
    good: list[tuple[int, ...]] = []
    for p in PERMS:
        m = mask_map(p)
        if all(rename(c, m) not in bad for c in anchors):
            good.append(p)
    return tuple(good)


def coverage_sets(
    bad: set[Cut], good: tuple[tuple[int, ...], ...],
) -> dict[Cut, int]:
    """Encode admissible labellings excluded by each transported charged cut."""
    covered: dict[Cut, int] = {}
    for i, perm in enumerate(good):
        inverse = tuple(1 << perm.index(1 << j) for j in range(N))
        images = mask_map(inverse)
        for c in bad:
            d = rename(c, images)
            covered[d] = covered.get(d, 0) | (1 << i)
    return covered


def overlap_bound(sets: list[int], size: int, total: int) -> int:
    """Count candidate largest sets surviving the overlap bound."""
    candidates = sorted(set(sets), key=int.bit_count, reverse=True)
    survivors = 0
    for i, pivot in enumerate(candidates):
        gains = sorted(((s & ~pivot).bit_count() for s in candidates[i+1:]),
                       reverse=True)
        if pivot.bit_count() + sum(gains[:size-1]) >= total:
            survivors += 1
    return survivors


def local_bound(bad: set[Cut], good: tuple[tuple[int, ...], ...]) -> None:
    """Use exact union and overlap bounds to guarantee small extensions."""
    good_count = len(good)
    b = Counter((len(c), profile(c)) for c in bad)
    orbit_sizes = {
        (k, pr): size for k in (FOUR, FOUR + 1) for pr, size in orbit_rows(k)
        if in_five_fold(k, sum(a.bit_count() == 1 for a in pr[0]))
    }
    if not b or not set(b) <= orbit_sizes.keys() or good_count < 1:
        sys.exit("wrong mask family or empty base")
    total = factorial(N)
    if any(total % orbit_sizes[g] or n > orbit_sizes[g] for g, n in b.items()):
        sys.exit("bad orbit size")
    worst, key = max((n * total // orbit_sizes[g], g) for g, n in b.items())
    size = orbit_sizes[key]
    bound = (good_count - 1) // worst
    sys.stdout.write(f"bad {len(bad)}; base {good_count}/{total}; "
                     f"worst {worst}/{total} from {b[key]}/{size} at {key}; "
                     f"guarantee {bound} extra cuts\n")
    threshold = good_count - bound * worst
    eligible = {g for g, n in b.items() if n * total >= threshold * orbit_sizes[g]}
    pool = {c for c in bad if (len(c), profile(c)) in eligible}
    covers = coverage_sets(pool, good)
    sets = [s for s in covers.values() if s.bit_count() >= threshold]
    left = overlap_bound(sets, bound + 1, good_count)
    sys.stdout.write(f"size {bound+1}: {len(eligible)} eligible orbits, "
                     f"{len(sets)} cuts, {left} possible pivots\n")
    if bound < FIVE or left:
        sys.exit("six-cut extension not certified")


def two_extra(
    bad: set[Cut], b: Counter[tuple[int, Profile]],
    sizes: dict[tuple[int, Profile], int],
) -> None:
    """Search for two charged cuts whose union can cover all labellings."""
    worst = max(Fraction(n, sizes[g]) for g, n in b.items())
    eligible = {g for g, n in b.items() if Fraction(n, sizes[g]) >= 1 - worst}
    pool = {c for c in bad if (len(c), profile(c)) in eligible}
    sets = coverage_sets(pool, PERMS)
    all_labels = (1 << len(PERMS)) - 1
    pairs = combinations(sorted(sets.items(), key=lambda z: sorted(z[0])), 2)
    pair = next(((sorted(a), sorted(d)) for (a, x), (d, y) in pairs
                 if x | y == all_labels), None)
    sys.stdout.write(f"two extras: {len(eligible)} eligible orbits, {len(sets)} cuts; "
                     f"potential cover={pair}\n")
    if pair is not None:
        sys.exit("two-cut extension not certified")


def full_gap() -> None:
    """Find cut orbits that cannot extend the target witness by label transport."""
    bad = Coverage(ROOT / "target6.json", TARGET6, "full").collect()
    b = Counter((len(c), profile(c)) for c in bad)
    sizes = {(k, pr): n for k in range(2, N+1) for pr, n in orbit_rows(k)}
    if not set(b) <= sizes.keys() or any(
        k >= FIVE or in_five_fold(k, sum(a.bit_count() == 1 for a in pr[0]))
        for k, pr in b
    ):
        sys.exit("target witness did not clear the claimed scope")
    for k in range(2, N + 1):
        rows = {g: n for g, n in b.items() if g[0] == k}
        exhausted = [g for g, n in rows.items() if n == sizes[g]]
        weight = max((Fraction(n, sizes[g]) for g, n in rows.items()), default=0)
        sys.stdout.write(f"size {k}: {sum(rows.values())} charged; "
                         f"{len(exhausted)} fully charged orbits; worst {weight}\n")
        if exhausted:
            sys.exit(f"single-cut extension not certified: {exhausted[:2]}")
    two_extra(bad, b, sizes)


def main() -> None:
    """Certify small extensions and optionally inventory the remaining gap."""
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--gap", action="store_true")
    args = cli.parse_args()
    if args.gap:
        full_gap()
    else:
        tab = ROOT.parent / "n7ineq" / "strong.json"
        replay = Coverage(tab, STRICT, "five")
        bad = replay.collect()
        local_bound(bad, admissible(bad))


if __name__ == "__main__":
    main()
