"""Fixed-cutoff coordinates of an active gate-layer graph with no guard-hull parent."""

from fractions import Fraction as Q

from chain_check import BASE, T2, Box, d2, label, rational, require
from extension_check import mix

D = 10**10
HUES = (6, 6, 4, 4, 4, 4, 6, 6)
EDGES = frozenset({(0, 1), (2, 3), (4, 5), (6, 7), (1, 3), (5, 7), (0, 4), (0, 6), (2, 4), (2, 6)})
SEEDS = (
    (-1262372854, 1936820437, 2107560471, 2076412843, 2107560471, 2107660471, 2024313523, -4734600088),
    (3988559272, -1275410686, -1275410686, -1266812332, -1150663590, 4257091872, 3311839648, 2416095618),
    (2052755683, -1189343934, -1176287891, 2065911727, 2057670481, 2057670481, 2065811727, -4729886341),
    (-1131305382, 3955772586, 3578852401, 3955872586, 3499455659, -1297501709, -1263644432, 2393074398),
    (1915352341, -1043734240, 1658219394, 2263927971, 1985597282, 2263827971, 2257676469, 4769251560),
    (-1242498716, 3470635061, -1200207208, 3840799502, 3840699502, -1275063821, -1275063821, -2445670432),
    (-1076496986, 2009164837, -1308388820, 2124660210, 2236994067, 2237197389, 1998814144, 4751799637),
    (3817559117, -1186704282, 3835199504, -1312045125, -1298318350, 3835299504, 3507200920, -2367945906),
)


LEAF_SEEDS = (
    (-1104310562, 4095858818, 3430314819, 4095958818, 3351360416, -1290993598, -1287195114, 2389092000),
    (3588592722, -1145013778, 3802238577, -1283464892, -1283464892, 3802338577, 3802238577, -2427536170),
)


def point(row: tuple[int, ...]) -> Box:
    """Contract after rational mass completion."""
    o = rational((Q(1, 8),) * len(BASE) + (Q(0),))
    return mix(rational(tuple(Q(x, D) for x in (D - sum(row[:-1]), *row))), o, Q(1, 10**8))


def points(core: list[Box]) -> tuple[Box, ...]:
    """Exact distances decide incidence."""
    ys = tuple(map(point, SEEDS))
    require(tuple(label(y) for y in ys) == HUES, "strict hue changed")
    for i, y in enumerate(ys):
        require(all(0 < (d := d2(y, p)).lo <= d.hi < T2 for p in core), "one new point still far to an original site")
        for j, z in enumerate(ys[:i]):
            d = d2(y, z)
            require(0 < d.lo <= d.hi < 1, "new points incompatible")
            require(d.lo > T2 if (j, i) in EDGES else d.hi < T2, "near-unit graph changed")
    return ys


def leaves(core: list[Box], ys: tuple[Box, ...]) -> tuple[Box, ...]:
    """Two active further probes, each hitting both reserve profiles."""
    zs = tuple(map(point, LEAF_SEEDS))
    require(tuple(map(label, zs)) == (4, 6), "wrong added leaf hue")
    for z, hits in zip(zs, ({1, 2}, {5, 6}), strict=True):
        require(all(d2(z, p).hi < T2 for p in core), "additional leaf attached to core")
        for i, y in enumerate(ys):
            d = d2(z, y)
            require(0 < d.lo <= d.hi < 1, "additional leaf incompatible")
            require(d.lo > T2 if i in hits else d.hi < T2, "additional leaf hits wrong roles")
    return zs
