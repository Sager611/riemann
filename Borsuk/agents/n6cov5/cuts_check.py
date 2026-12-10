"""Exact extra pair certificate and longitudinal bound arithmetic."""

from argparse import ArgumentParser
from itertools import combinations, product

from check import (
    ALPHA,
    CUT,
    GAMMA,
    HEIGHT,
    LENS,
    R2,
    H,
    K,
    Q,
    Vec,
    add,
    diff2,
    dot,
    norm2,
    perp,
    require,
    scale,
    seed,
    sub,
    unit,
)


def f(d: Q) -> Q:
    return (1 + 4 * d - 2 * d * d) / 6


def constants() -> None:
    w02, a2 = 3 * ALPHA**2, 3 * HEIGHT**2
    ell = Q(3, 4) - R2 - w02 - a2
    k2 = 4 * w02 + Q(49, 50) * K * K
    a_hi, sig_lo, k_hi = Q(349, 1000), Q(989, 1000), Q(176, 1000)
    c, slope, dt = Q(14, 100), Q(707, 1000), Q(1012, 1000)
    require(a2 < a_hi**2 and sig_lo**2 < Q(49, 50) and k2 < k_hi**2, "circle constants")
    require(2 * a_hi < slope * sig_lo and dt * sig_lo > 1, "longitudinal slopes")
    require(
        Q(613, 1000) ** 2 > R2 and ell + k_hi * Q(613, 1000) < Q(365, 1000) * sig_lo,
        "general width",
    )
    require(
        R2 - Q(36, 100) ** 2 - c * c < Q(476, 1000) ** 2
        and ell + k_hi * Q(476, 1000) < Q(339, 1000) * sig_lo,
        "restricted width",
    )
    require(R2 - Q(33, 100) ** 2 < Q(517, 1000) ** 2, "high-q radius cap")
    require(
        norm2(LENS[0]) < Q(45, 1000) ** 2 and 3 * Q(255, 1000) ** 2 < Q(442, 1000) ** 2,
        "lender transverse caps",
    )
    require(
        3 * (GAMMA**2 + Q(255, 1000) ** 2) + (1 + 1 / K**2) * norm2(LENS[0])
        < R2 - Q(32, 1000),
        "lender defect",
    )
    require(
        f(Q(32, 1000)) - 2 * (Q(442, 1000) * c + Q(45, 1000) * Q(613, 1000))
        > Q(1, 200),
        "lender borrower gate",
    )

    hi = Q(33, 100)
    m = Q(339, 1000)
    small, large = Q(36, 100), Q(517, 1000)
    top = m + slope * hi
    at_corner = max(
        (m + slope * q) * (m + slope * p) - 2 * q * p
        for q, p in product((c, hi), repeat=2)
    )
    slope1, slope2 = small * slope - 2 * c, large * slope - 2 * hi
    require(slope1 < 0 and slope2 < 0, "sign for replacing q by lower end")
    for d in (Q(0), c):
        require(
            f(d) - small * (Q(365, 1000) + dt * d) - slope1 * c > Q(1, 200),
            "small planar coordinate",
        )
        require(
            f(d) - large * (m + dt * d) - slope2 * c > Q(1, 200),
            "large longitudinal coordinate",
        )
        require(
            f(d) - at_corner - top * dt * d - (dt * d) ** 2 / 4 > Q(1, 200),
            "moderate q corners",
        )
    require(f(c) - (R2 - c / 2 - 3 * c * c) > Q(1, 200), "large total defect")

    subsets = tuple(
        frozenset({0, *(j + 1 for j in range(3) if bits & (1 << j))})
        for bits in range(8)
    )

    def profile_energy(triple: tuple[frozenset[int], ...]) -> Q:
        return sum(
            (Q(len(a & b), len(a) * len(b)) for a, b in combinations(triple, 2)), Q(0)
        )

    require(
        min(map(profile_energy, product(subsets, repeat=3))) == Q(2, 3),
        "same-contact triple prefix minimum",
    )
    second = tuple(
        frozenset({1, *(j for j in range(4) if j != 1 and bits & (1 << j))})
        for bits in range(16)
        if not bits & 2
    )
    hubs = tuple(a for a in subsets if 1 in a)
    require(
        min(map(profile_energy, product(subsets, second, hubs))) == Q(1, 2),
        "tied distinct-contact prefix minimum",
    )
    require(Q(348, 1000) ** 2 < a2 and Q(49, 50) > 2 * a2, "tied lender slope")
    td = Q(1, 100)
    require(
        R2 - Q(1, 4) + td + 2 * td**2 < Q(368, 1000) ** 2
        and Q(1, 4) - 2 * td - 2 * td**2 > Q(479, 1000) ** 2,
        "tied lender radii",
    )
    require(
        2 * Q(348, 1000) * Q(479, 1000) > ell + td + Q(176, 1000) * Q(368, 1000),
        "tied lender defect gate",
    )


def distinct_scalar() -> None:
    # All radicals are kept in intervals; w, h and m denote axial norms.
    q, s, r, planar = Q(477, 2000), Q(472, 1000), Q(474, 1000), Q(478, 1000)
    d, d_h = Q(1, 2000), Q(14, 1000)
    total = 2 * d + d_h
    wlo, whi = Q(304, 1000), Q(305, 1000)
    hlo, hhi = Q(371, 1000), Q(372, 1000)
    mlo, mhi = Q(204, 1000), Q(205, 1000)
    require(wlo**2 < R2 - d - q * q - r * r < whi**2, "relaxed borrower axial norm")
    require(hlo**2 < R2 - d_h - s * s < hhi**2, "relaxed lender axial norm")
    require(
        mlo**2 < Q(1, 2) - 4 * d - 4 * q * q - planar * planar < mhi**2,
        "relaxed midpoint",
    )
    require(
        whi - wlo < mlo < mhi < 2 * wlo and r < planar < 2 * r,
        "relaxed pair directions",
    )
    require(
        s * s > Q(1, 4) - 2 * d_h - 2 * d_h * d_h and total < Q(1, 8),
        "relaxed tied height",
    )
    axlo, axhi, kaplo = Q(34814, 100000), Q(34815, 100000), Q(17549, 100000)
    require(
        axlo**2 < 3 * HEIGHT**2 < axhi**2
        and kaplo**2 < Q(77, 2500)
        and Q(99, 100) ** 2 > Q(49, 50),
        "relaxed width constants",
    )
    require(
        Q(251097, 1000000) + d + 2 * axlo * q + kaplo * wlo > Q(99, 100) * r,
        "relaxed borrower width",
    )
    require(
        Q(251097, 1000000) + d_h - 2 * axhi * s + kaplo * hlo > 0,
        "relaxed lender width",
    )
    require(
        R2 - d + Q(341448, 1000000) - Q(451, 1000) * wlo + Q(878, 1000) * q < 1,
        "relaxed borrower lender mean",
    )
    require(
        R2 - d_h + Q(341448, 1000000) - Q(451, 1000) * hlo - Q(884, 1000) * s < 1,
        "relaxed tied lender mean",
    )
    debt = 2 * s * q
    conflict = 2 * r * r - planar * planar - 2 * q * q
    require(debt > f(d + d_h), "relaxed individual contact debts")
    require(
        2 * debt > Q(1, 2) + 2 * (d + d_h) - 2 * hlo * mlo, "relaxed joint axial drag"
    )
    require(
        conflict > max(-4 * d * d, 2 * d + Q(1, 4) - 2 * wlo * wlo),
        "relaxed dedicated debt",
    )
    require(
        conflict + 2 * debt > Q(1, 2) + 2 * (total + d_h) / 3 - 4 * total * total / 3,
        "relaxed total debt",
    )
    require(
        3 * (Q(1, 8) - total) > (2 * q - s) ** 2 + planar * planar + (hhi - mlo) ** 2,
        "relaxed centroid",
    )


def sites(*, mutate: bool) -> tuple[Vec, ...]:
    a = seed(173, -167, 173, -175, 320, -174)
    b0 = seed(3, 423, 3, 140, -309, 140)
    c = seed(329, 161, 185, -62, 433, -56)
    d0 = seed(-256, 6, -183, -69, -63, 446)
    b = add(a, scale(Q(999, 1000) if mutate else Q(1), unit(sub(b0, a))))
    d = add(c, unit(sub(d0, c)))
    return a, b, c, d


def witness(*, mutate: bool) -> None:
    pts = sites(mutate=mutate)
    for i, j in combinations(range(4), 2):
        d2 = diff2(pts[i], pts[j])
        if (i, j) in {(0, 1), (2, 3)}:
            require(d2 == 1, f"missing prescribed edge {i}-{j}")
        else:
            require(d2 < 1, f"cross pair {i}-{j}")
    centre = (*scale(ALPHA, H[0]), *scale(HEIGHT, H[0]))
    lo, hi = Q(-255, 1000), Q(-254, 1000)
    require(
        lo < hi < HEIGHT and (HEIGHT - hi) ** 2 < Q(519, 2500) < (HEIGHT - lo) ** 2,
        "lender enclosure",
    )
    frame = tuple(scale(Q(-1), h) for h in H)
    cc, dd = [], []
    for i, p in enumerate(pts):
        w, b = p[:3], p[3:]
        require(norm2(p) < R2 and norm2(b) > CUT**2, f"norm/height {i}")
        slack = Q(3, 4) - diff2(p, centre)
        require(
            slack > 0 and slack**2 > Q(49, 50) * norm2(perp(add(b, scale(K, w)))),
            f"circle {i}",
        )
        require(
            all(norm2(p) + R2 + max(Q(0), -dot(h, w)) * Q(5, 7) < 1 for h in H),
            f"contact {i}",
        )
        for v, z in product(LENS, (lo, hi)):
            w_l = sub(scale(GAMMA, H[0]), scale(1 / K, v))
            b_l = add(scale(z, H[0]), v)
            require(diff2(w, w_l) + diff2(b, b_l) < 1, f"lender {i}")
        q_times_rt3 = dot(H[0], b)
        if i < 2:
            require(q_times_rt3 <= 0 or q_times_rt3**2 < 3 * Q(1, 10) ** 2, "low q cut")
        else:
            require(
                q_times_rt3 > 0 and q_times_rt3**2 > 3 * Q(17, 100) ** 2, "high q cut"
            )
        cs = tuple(dot(h, w) for h in H)
        ds = tuple(dot(h, b) for h in frame)
        cc.append(tuple(i for i, v in enumerate(cs) if v == max(cs)))
        dd.append(tuple(i for i, v in enumerate(ds) if v == max(ds)))
    require(
        cc == [(0,), (0,), (0,), (2,)] and dd == [(1,), (2,), (1,), (1,)],
        "strict branch lists",
    )
    # Prescribed subrule forces C on 0,1 for t>=.17, or D on 2,3 for t<.17.
    # Actual lists admit repair D1,D2,C0,C2 on the only unit edges.
    repair = (dd[0][0] + 3, dd[1][0] + 3, cc[2][0], cc[3][0])
    require(repair[0] != repair[1] and repair[2] != repair[3], "actual-list repair")


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument(
        "--mutate", action="store_true", help="remove the contact-side unit edge"
    )
    constants()
    distinct_scalar()
    witness(mutate=parser.parse_args().mutate)
    print("PASS: longitudinal bounds, both strict unit pairs, actual-list repair")
