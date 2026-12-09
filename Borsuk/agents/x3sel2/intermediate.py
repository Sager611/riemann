"""Exact all-owner third-fan census in the lower hard and upper loan bands."""

# ruff: noqa: INP001
from argparse import ArgumentParser
from collections import Counter
from dataclasses import dataclass
from fractions import Fraction as Q
from itertools import combinations, product
from sys import stdout

from fans import Direction, Point, require
from fork import fork
from loans import bits, loan_signs, neighbours
from packed import Triple, cmp, colours, options, ray, touches
from skew import CUT, ZERO, Position, _d2, _integers, _sq, certify, orbit
from stars import X_B, X_U, spin
from third import Instance, parity_points
from window import L, _direct, merge, span, span_ok, windows

OWNERS = range(3)
T2 = Q(998001, 10**6)
FULL = frozenset(range(5))
UPPER_R = Q(5771, 10000)
SKELETON_SIZE = 3
LAST_FOR_UPPER = 2
FULL_LOWER_LIFT = 6


def lower(m: int) -> tuple[Position, ...]:
    """Lift the tight fork to two hard triples and one owner of size m."""
    cs = fork(phi=Q(1), centre_u=Q(268, 1000))
    v = orbit((X_B, ZERO))
    leaves = [(X_U, ZERO, *p) for p in v]
    leaves.extend((X_U, ZERO, *spin(p, Q(1, 100_000))) for p in v[: m - 3])
    centres = [(*c[:2], *p) for c in cs[3:5] for p in orbit(c[2:])]
    return (*cs[:3], *leaves, *centres)


def upper(m: int) -> tuple[Position, ...]:
    """Compress the parity example to the lower edge of the upper band."""
    r = UPPER_R
    cs = tuple((*p, ZERO, ZERO) for p in orbit((r, ZERO)))
    extra = (r - 1, ZERO, ZERO, ZERO)  # Unit from the first contact.

    def scale(row: Point) -> Position:
        c = r / 10**8
        a, b, d, e = row
        return c * a, c * b, c * d, c * e

    pts = tuple(map(scale, parity_points()))
    more = tuple(
        (*p[:2], *spin(p[2:], Q(t, 10**7)))
        for p, t in zip((pts[0], pts[1], pts[0], pts[1]), (1, -1, 2, -2), strict=True)
    )
    return (*cs, extra, *pts, *more[: m - 2])


def certify_upper(pts: tuple[Position, ...]) -> Instance:
    """Check exact unit cap, contacts, fixed exterior ties and all lists."""
    scale, ps = _integers(pts)
    top = scale**2
    rad = (scale * UPPER_R) ** 2
    require(CUT < UPPER_R**2 < Q(1, 3), "upper band")
    cs, ext, patch = ps[:3], ps[:4], ps[4:]
    orig = (0, 0, 0, 0)
    require(tuple(map(sum, zip(*cs, strict=True))) == orig, "centred contacts")
    require(all(_d2(c, orig) == rad for c in cs), "contact radius")
    require(len(set(ps)) == len(ps), "distinct")
    require(all(_d2(x, orig) <= rad for x in ps), "ball")
    require(max(_d2(x, y) for x, y in combinations(ps, 2)) == top, "unit diameter")
    require(all(16 * _sq(x[2:]) <= top for x in ext), "exterior depth")
    require(all(16 * _sq(x[2:]) > top for x in patch), "patch depth")

    def own(x: Point, *, strict: bool) -> int:
        ds = tuple(_d2(x, p) for p in cs)
        require(not strict or ds.count(min(ds)) == 1, "strict patch owner")
        return ds.index(min(ds))

    def far(x: Point, y: Point) -> bool:
        return _d2(x, y) >= T2 * top

    ext_c = tuple(own(x, strict=False) for x in ext)
    require(
        all(
            ext_c[i] != ext_c[j] or not far(ext[i], ext[j])
            for i, j in combinations(range(len(ext)), 2)
        ),
        "exterior proper",
    )
    own_patch = tuple(own(x, strict=True) for x in patch)
    ideal = patch[0]
    require(ideal[3] == 0 and ideal[2] > 0, "reference fibre radius")
    dr = scale * Q(1, 10_000)
    require(
        all(
            x[:2] == ideal[:2]
            and (ideal[2] - dr) ** 2 <= _sq(x[2:]) <= (ideal[2] + dr) ** 2
            for x, owner in zip(patch, own_patch, strict=True)
            if owner == LAST_FOR_UPPER
        ),
        "upper third owner is a thick fibre",
    )
    lists = tuple(
        FULL - {k for k, y in zip(ext_c, ext, strict=True) if far(x, y)} for x in patch
    )
    require(all(i in a for i, a in zip(own_patch, lists, strict=True)), "own survives")
    edges = {
        (i, j) for i, j in combinations(range(len(patch)), 2) if far(patch[i], patch[j])
    }
    return Instance(patch, edges, own_patch, neighbours(edges, len(patch)), lists)


def tags(ins: Instance, k: int, anchors: int) -> frozenset[Direction]:
    """Actual far-bearing set in the last owner, including all ties."""
    return frozenset(
        ray(*ins.points[i][2:]) for i in ins.ids(k) if ins.adj[i] & anchors
    )


def legal(ins: Instance, fs: Triple, plus: int) -> bool:
    """Check a complete permitted assignment against actual edge/list data."""
    cs = colours(fs, ins.owners, plus)
    return all(c in li for c, li in zip(cs, ins.lists, strict=True)) and all(
        cs[i] != cs[j] for i, j in ins.edges
    )


def brute(ins: Instance, fs: Triple) -> bool:
    """Independent direct enumeration of all active choices."""
    active = tuple(bits(fs[0].active | fs[1].active | fs[2].active))
    return any(
        legal(ins, fs, sum(t << i for t, i in zip(vals, active, strict=True)))
        for vals in product((0, 1), repeat=len(active))
    )


@dataclass(frozen=True)
class Result:
    """Counts concern masks, not angular bin lengths."""

    stats: Counter[str]
    repair: tuple[int, ...] | None
    loan: tuple[int, ...] | None


def check(ins: Instance, k: int, *, loan_free: bool, singleton: bool = False) -> Result:
    """For a designated last owner, try every first pair, order and half."""
    _, opts = options(ins.points, ins.owners, ins.adj)
    i, j = (i for i in OWNERS if i != k)
    stats: Counter[str] = Counter()
    repair = loan = None
    for a, b in product(opts[i], opts[j]):
        if singleton and any(
            f.active or (f.r3 | f.r4).bit_count() != 1 for f in (a, b)
        ):
            continue
        if touches(a.r3, b.r3, ins.adj) or touches(a.r4, b.r4, ins.adj):
            continue
        stats["pair"] += 1
        u, v = a.r3 | b.r3, a.r4 | b.r4
        t, s = tags(ins, k, u), tags(ins, k, v)
        gaps = {shift: windows(merge(t, s, shift)) != () for shift in (2, 4)}
        require(
            all(ok == _direct(t, s, shift) for shift, ok in gaps.items()),
            "order-specific determinant gap",
        )
        gap = any(gaps.values())
        stats["span_pair"] += span_ok(t, s)
        stats["over_half"] += cmp(span(t), L) > 0 and cmp(span(s), L) > 0
        stats["gap_pair"] += gap
        has_legal_reserves = False
        for c in opts[k]:
            if touches(u, c.r3, ins.adj) or touches(v, c.r4, ins.adj):
                continue
            has_legal_reserves = True
            stats["triangle"] += 1
            fs = (
                (a, b, c) if k == LAST_FOR_UPPER else (a, c, b) if k == 1 else (c, a, b)
            )
            active = any(f.active for f in fs)
            require(not loan_free or not active, "loan-free reduction")
            plus = loan_signs(fs, ins.owners, ins.adj, ins.lists)
            require(
                (plus is not None) == brute(ins, fs), "loan reachability vs all signs"
            )
            if plus is not None:
                require(legal(ins, fs, plus), "exact repair")
                cs = colours(fs, ins.owners, plus)
                stats["wins"] += 1
                if active:
                    stats["loan_win"] += 1
                    loan = cs
                else:
                    repair = cs
            else:
                stats["loan_fail"] += 1
        require(not has_legal_reserves or gap, "gap necessary")
        require(not loan_free or gap == has_legal_reserves, "gap iff actual reserves")
    return Result(stats, repair, loan)


def lower_control(m: int, *, mutate: bool) -> None:
    """Test the strict span rule with all target-owner choices unfrozen."""
    pts = lower(m)
    if mutate:
        pts = pts[:3] + pts[4:]
    ins, r = certify(pts, gram_den=1)
    require(all(a == FULL for a in ins.lists), "lower actual lists")
    if not mutate:
        require(tuple(ins.owners.count(k) for k in OWNERS) == (m, 3, 3), "sizes")
        phases = tuple(i % 3 for i in range(m)) + (0, 1, 2) * 2
        require(
            ins.edges
            == {
                (i, j)
                for i in range(m)
                for j in range(m, m + 6)
                if phases[i] != phases[j]
            },
            "phase-matched fork graph",
        )
    for k in OWNERS:
        got = check(ins, k, loan_free=True)
        require(got.repair is not None, "adaptive repair")
        require(not got.stats["span_pair"], "all role orders defeat strict span-sum")
        stdout.write(f"lower {m=} {k=} {r=} {got.stats}, repair={got.repair}\n")
        if m == FULL_LOWER_LIFT and k == 0:
            require(
                got.stats["over_half"] == got.stats["pair"], "both spans strictly >120"
            )
    if m == SKELETON_SIZE:
        for i in range(3, len(pts)):
            sub, _ = certify(pts[:i] + pts[i + 1 :], gram_den=1)
            require(
                any(check(sub, k, loan_free=True).stats["span_pair"] for k in OWNERS),
                "deletion-minimal lower span obstruction",
            )


def same_gap_control() -> None:
    """Replay the inherited F7 with both singleton anchors held in reserves."""
    ins, _ = certify(fork(phi=Q(1), centre_u=Q(268, 1000)), gram_den=1)
    got = check(ins, 0, loan_free=True, singleton=True)
    require(got.repair is not None, "same reserve repairs the inherited tight fork")
    a, b, *_ = got.repair or ()
    require(a == b and a in {3, 4}, "both anchors share that reserve")


def main(*, mutate: bool) -> None:
    """Run exactly the two discriminating fixture families and F7 control."""
    if mutate:
        lower_control(3, mutate=True)
        return
    same_gap_control()
    for m in (3, 4, 5, 6):
        lower_control(m, mutate=False)
    for m in (4, 5, 6):
        ins = certify_upper(upper(m))
        require(len(ins.ids(LAST_FOR_UPPER)) == m, "upper fourth to sixth patch vertex")
        got = check(ins, LAST_FOR_UPPER, loan_free=False)
        require(
            got.repair is not None and got.loan is not None,
            "pure and live-loan repairs",
        )
        single = check(ins, LAST_FOR_UPPER, loan_free=False, singleton=True)
        require(single.repair is not None, "pure repair with two singleton anchors")
        deleted = tuple(tuple(sorted(FULL - a)) for a in ins.lists)
        stdout.write(
            f"upper {m=} {got.stats}, {deleted=}, pure={got.repair}, loan={got.loan}\n"
        )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument(
        "--mutate", action="store_true", help="remove a hard-triple vertex"
    )
    main(mutate=parser.parse_args().mutate)
