"""Exact anchor-locked packets and quotient enumeration of all F5 gate palettes."""

# ruff: noqa: INP001, T201

from __future__ import annotations

from fractions import Fraction as Q
from itertools import combinations, product
from sys import argv
from typing import NamedTuple, TypeAlias

from fork_check import Sample, fixture, graph
from gate_hull import (
    BASE,
    NEUTRAL,
    RAY,
    RESERVE,
    T2,
    B,
    C,
    Pair,
    dist_cmp,
    proper,
    require,
    sign,
)

Palette: TypeAlias = frozenset[int]
Signature: TypeAlias = tuple[Palette, Palette]
Wings: TypeAlias = tuple[tuple[int, ...], tuple[int, ...]]
COLORS = NEUTRAL | {RESERVE}
DIAGONALS = ((4, 7), (6, 5))
LO, HI = -Q(21, 1000), -Q(19, 1000)
T_LO, T_HI = Q(39, 100), Q(2, 5)
V_HIGH = Q(14, 100)
H_LO, H_HI = Q(24, 100), Q(241, 1000)
GAP = Q(999, 1000)
BR_LO, BR_HI = -Q(57, 1000), -Q(56, 1000)
BT_LO, BT_HI = Q(458, 1000), Q(46, 100)
BV_LO, BV_HI = Q(13, 100), Q(15, 100)
TILT = Q(1, 1000)
MASK_COUNT = 64


class Core(NamedTuple):
    """Base F5 graph and gate vertices indexed by physical height signs (-,+)."""

    data: tuple[Sample, ...]
    far: set[Pair]
    old: tuple[int, ...]
    active: frozenset[int]
    ports: Wings
    open: Wings
    pinned: tuple[int, int]


class Packet(NamedTuple):
    """Side and high diagonal, with six locks or a four-lock bridge."""

    side: int
    high: tuple[int, int]
    bridge: bool = False

    @property
    def palette(self) -> Palette:
        """Colours surviving the pinned anchor neighbours."""
        return COLORS if self.bridge else frozenset((*self.high, RESERVE))

    def relation(self, other: Packet) -> int:
        """Return -1 for incompatibility, 1 for a unit edge, 0 for a short pair."""
        if self.side == other.side or self.high == other.high:
            return 0
        return 1 if self.bridge and other.bridge else -1


def height(ell: Q) -> Q:
    """Height magnitude for the two exact gate contacts."""
    k = Q(3, 16) + C * C / 2 - C / 4
    return (Q(1, 2) - k - (1 + 2 * C) * ell) / (2 * B)


def mean(ell: Q) -> Q:
    """Average of the two high coordinates."""
    return (1 - 6 * ell) / 2


def amplitude2(ell: Q) -> Q:
    """Positive square from the six exact anchor contacts."""
    return Q(1, 2) + ell - height(ell) ** 2 - 3 * ell * ell - mean(ell) ** 2


def check_constants() -> None:
    """Replay rational bounds for all packet parameters, not just the sample."""
    require(
        sign(-B - H_LO, Q(1)) > 0
        and sign(-B - H_HI, Q(1)) < 0
        and T_LO < height(HI) <= height(LO) < T_HI,
        "bad layer or packet heights",
    )
    require(
        amplitude2(LO) > 0 and Q(1, 2) + HI - T_LO**2 - mean(HI) ** 2 < V_HIGH**2,
        "bad diagonal coordinate envelope",
    )
    same_support = 3 * (HI - LO) ** 2 + (mean(LO) - mean(HI) + 2 * V_HIGH) ** 2
    disjoint_max = 2 * ((mean(LO) - LO) ** 2 + V_HIGH**2 + (HI - LO) ** 2)
    disjoint_min = 2 * (mean(HI) - HI) ** 2
    require(
        max(same_support + 4 * T_HI**2, disjoint_max + (T_HI - T_LO) ** 2) < Q(3, 4)
        and disjoint_min + 4 * T_LO**2 > 1,
        "packet separation bounds fail",
    )
    old_layer = (
        Q(1, 2)
        + HI
        + Q(7, 16)
        + H_HI**2
        + 2 * H_HI * T_HI
        - (mean(HI) - V_HIGH + 3 * LO) / 2
    )
    require(
        max(old_layer, 1 + HI - mean(HI) + V_HIGH, 1 - 4 * B * T_LO) < GAP
        and GAP + 5 * RAY < T2 < (1 - RAY) ** 2,
        "packet-core lifting bound fails",
    )
    bridge_bounds()


def bridge_bounds() -> None:
    """Enclose the bridge surds and every mixed-kind cross pair exactly."""
    require(
        (2 - 8 * BR_HI) ** 2 < 6 - 16 * TILT**2 < (2 - 8 * BR_LO) ** 2
        and BT_LO < height(BR_HI) <= height(BR_LO) < BT_HI,
        "bridge height envelope fails",
    )
    mb_lo, mb_hi = Q(1, 4) - BR_HI, Q(1, 4) - BR_LO
    vmin = Q(1, 2) + BR_LO - BT_HI**2 - 2 * BR_LO**2 - 2 * mb_hi**2 - TILT**2
    vmax = Q(1, 2) + BR_HI - BT_LO**2 - 2 * BR_HI**2 - 2 * mb_lo**2 - TILT**2
    require(2 * BV_LO**2 < vmin <= vmax < 2 * BV_HI**2, "bridge planar envelope fails")
    high_lo, high_hi = mb_lo + BV_LO, mb_hi + BV_HI
    low_lo, low_hi = mb_lo - BV_HI, mb_hi - BV_LO
    shift = (V_HIGH + TILT) ** 2 + TILT**2 + 2 * (HI - BR_LO) ** 2
    require(
        (mean(HI) - low_hi) ** 2 + (high_lo - HI) ** 2 + (BT_LO + T_LO) ** 2 > 1
        and (mean(LO) - low_lo) ** 2 + (high_hi - LO) ** 2 + shift + (BT_HI - T_LO) ** 2
        < GAP
        and (mean(LO) - high_lo) ** 2 + (low_hi - LO) ** 2 + shift + (BT_HI + T_HI) ** 2
        < GAP
        and max(4 * BT_HI**2, 8 * BV_HI**2) < GAP,
        "mixed packet comparisons fail",
    )
    require(
        min(low_lo - TILT, BV_LO) > 0
        and max(
            1 + BR_HI - (low_lo - TILT),
            Q(1, 2)
            + BR_HI
            + Q(7, 16)
            + H_HI**2
            + 2 * H_HI * BT_HI
            - (Q(1, 2) - TILT) / 2,
            1 - 4 * B * BT_LO,
        )
        < GAP,
        "bridge-core gap fails",
    )


def core_graph() -> Core:
    """Compute the exposed gate ports and activity on the exact F5 graph."""
    data = fixture(mutate=False)
    far = graph(data)
    old = tuple(s.x.label for s in data)
    active = frozenset(v for i, j in far if old[i] == old[j] for v in (i, j))

    def gates(wing: int) -> tuple[int, ...]:
        return tuple(
            i
            for i, s in enumerate(data)
            if s.parent.kind == "gate" and s.parent.wing == -wing
        )

    ports = gates(-1), gates(1)
    opened = (
        tuple(i for i in ports[0] if i in active),
        tuple(i for i in ports[1] if i in active),
    )
    pinned = (
        next(i for i in ports[0] if i not in active),
        next(i for i in ports[1] if i not in active),
    )
    require(
        [len(row) for row in ports] == [4, 4]
        and [len(row) for row in opened] == [3, 3]
        and all((min(i, j), max(i, j)) in far for i, j in product(*ports))
        and (old[pinned[0]], old[pinned[1]]) == (2, 1),
        "wrong F5 interface",
    )
    require(
        all(dist_cmp(z.x, z.parent.x, (2 * RAY) ** 2) <= 0 for z in data),
        "wrong F5 displacement",
    )
    return Core(data, far, old, active, ports, opened, pinned)


def packet_ports(core: Core, p: Packet) -> set[int]:
    """Derive far contacts from exact equations and the gap estimates."""
    wing = 2 * p.side - 1
    if not p.bridge:
        for s in core.data:
            if (
                s.parent.kind == "layer"
                and s.parent.wing == -wing
                and not s.parent.x.high.intersection(p.high)
            ):
                ell = -Q(1, 50)
                lower = (
                    Q(1, 2)
                    + ell
                    + Q(7, 16)
                    + H_LO**2
                    - 2 * ell
                    + 2 * H_LO * height(ell)
                )
                require(
                    lower <= 1,
                    "anchor-locked packet incompatible with a retained layer",
                )
    require(p.high in DIAGONALS, "no certificate for this high pair")
    exposed = set(core.ports[1 - p.side]) | (set(BASE) - p.palette)
    matching = {i for i in exposed if core.old[i] == p.high[0]}
    require(bool(matching) and matching <= core.active, "packet changes core activity")
    require(
        {core.old[i] for i in exposed if i not in core.active} == set(BASE) - p.palette,
        "wrong actual anchor-locked exterior deletions",
    )
    return exposed


def possible(core: Core, sig: Signature, pair: Palette | None) -> dict[int, int] | None:
    """Realize the signature, including the only possible extra port swap."""
    row = dict(enumerate(core.old))
    for i in core.active:
        site = core.data[i].parent
        if site.kind == "layer":
            row[i] = min(site.group)
    for side, palette in enumerate(sig):
        ports = core.open[side]
        pin = core.pinned[side]
        if len(palette) > len(ports):
            if len(palette) > len(ports) + 1:
                return None
            choices = [
                j
                for j in sorted(palette)
                if (pair is None and j in NEUTRAL)
                or pair == frozenset({core.old[pin], j})
            ]
            if not choices:
                return None
            row[pin] = choices[0]
        picks = iter(sorted(palette - {row[pin]}))
        for i in ports:
            filler = 3 if side == 0 else int(0 in core.data[i].parent.group)
            row[i] = next(picks, filler)
    return row


def check_row(
    core: Core,
    sig: Signature,
    pair: Palette | None,
    row: dict[int, int],
) -> None:
    """Check the anchored colouring and exact exterior reciprocity."""
    f = set(range(len(core.data))) - core.active
    require(
        proper(core.far, row)
        and all(row[i] == i for i in BASE)
        and all(
            COLORS & {row[i] for i in ports} == expected
            for ports, expected in zip(core.ports, sig, strict=True)
        )
        and all(
            row[i] == core.old[i]
            or (pair is None and row[i] in BASE)
            or (pair is not None and pair == frozenset({row[i], core.old[i]}))
            for i in f
        )
        and all(
            (row[i] == core.old[j]) == (row[j] == core.old[i])
            for i, j in core.far
            if i in f and j in f
        ),
        "signature repair or reciprocity fails",
    )


def check_common_table(
    core: Core,
    attachments: dict[Packet, set[int]],
    masks: tuple[tuple[Packet, ...], ...],
) -> None:
    """Verify one common eight-colour comparator, already with no swaps."""
    plain = dict(enumerate(core.old))
    for i in core.active:
        site = core.data[i].parent
        if site.kind == "layer":
            plain[i] = min(site.group)
        elif site.kind == "gate":
            plain[i] = 4 if site.wing > 0 else 6
    for subset in masks:
        colours = plain.copy()
        far = core.far.copy()
        for i, p in enumerate(subset, start=len(core.data)):
            colours[i] = (
                (5 if p.side == 0 else 7)
                if p.bridge
                else min(set(p.high) - {plain[j] for j in attachments[p]})
            )
            far.update((j, i) for j in attachments[p])
        far.update(
            (i, j)
            for (i, p), (j, q) in combinations(
                enumerate(subset, start=len(core.data)),
                2,
            )
            if p.relation(q) == 1
        )
        require(proper(far, colours), "common frozen eight-colouring fails")


def check_profiles(core: Core, packets: tuple[Packet, ...]) -> None:
    """Exhaust signature profiles for each pair and all admissible packet subsets."""
    profiles = tuple(
        (
            frozenset(j for j, s in zip(sorted(COLORS), states, strict=True) if s == 0),
            frozenset(j for j, s in zip(sorted(COLORS), states, strict=True) if s == 1),
        )
        for states in product((-1, 0, 1), repeat=len(COLORS))
    )
    masks = tuple(
        ss
        for n in range(len(packets) + 1)
        for ss in combinations(packets, n)
        if all(p.relation(q) >= 0 for p, q in combinations(ss, 2))
    )
    require(len(masks) == MASK_COUNT, "wrong admissible packet count")
    check_common_table(core, {p: packet_ports(core, p) for p in packets}, masks)
    mode: tuple[Palette | None, ...] = (
        frozenset(),
        *(frozenset(p) for p in combinations(range(RESERVE + 1), 2)),
        None,
    )
    for pair in mode:
        counts = dict.fromkeys(masks, 0)
        for sig in profiles:
            row = possible(core, sig, pair)
            if row is not None:
                check_row(core, sig, pair, row)
                left, right = (COLORS - s for s in sig)
                require(
                    any(a != b for a, b in product(left, right)),
                    "no global bridge colours",
                )
                for ss in masks:
                    if all(p.palette - sig[1 - p.side] for p in ss):
                        counts[ss] += 1
        require(min(counts.values()) > 0, "empty admissible intersection")
        if pair is None or not pair:
            total, floor = (241, 225) if pair is None else (221, 213)
            require(
                counts[()] == total and min(counts.values()) == floor,
                "wrong quotient counts",
            )
            name = "arbitrary batches" if pair is None else "empty batch"
            print(f"{name}: {total} gate signatures; minimum {floor} survive")
    print(
        f"{len(masks)} admissible subsets; all 28 base pairs and 8 reserve pairs pass; "
        "one frozen eight-colouring covers them",
    )


def main() -> None:
    """Run the profile certificate; mutant replaces one diagonal by a side."""
    require(argv[1:] in ([], ["--mutate"]), "unknown argument")
    check_constants()
    core = core_graph()
    packets = tuple(
        Packet(side, high, bridge)
        for side, high, bridge in product(range(2), DIAGONALS, (False, True))
    )
    if argv[1:]:
        packet_ports(core, Packet(0, (4, 5)))
    check_profiles(core, packets)


if __name__ == "__main__":
    main()
