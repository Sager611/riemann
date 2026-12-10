"""Replay exact theta geometry, actual masks and endpoint relations."""
# ruff: noqa: INP001

from fractions import Fraction as Q
from itertools import combinations, pairwise, product
from sys import argv

from check import CUT, D2, DIAM2, EPS, LOW2, fail, positive

S, T, N_H = Q(".04"), Q(".00001"), Q(".99")
MU = 3 * EPS / 4
KAPPA = MU / (2 * S**2)
R2 = (3 - MU - 2 * S**2) / 4
N = R2 + S**2
RLO, RHI = Q(".865"), Q(".866")
K = (3 - N_H - N) / 2
TAU, LAM = Q(80, 1601), Q(1599, 1601)
PLO, PHI, ZLO, ZHI = Q(".72"), Q(".73"), Q(".61"), Q(".70")
A0, A1, A2, B0, B1, B2 = range(6)
A = frozenset({A0, A1, A2})
B = frozenset({B0, B1, B2})
ALL = A | B


def require(label: str, *, ok: bool) -> None:
    """Fail closed under optimization."""
    if not ok:
        fail(label)


def geometry() -> None:
    """Check the scalar envelopes for all 21 points."""
    require("orthogonal tilt", ok=TAU**2 + LAM**2 == 1)
    positive("radius bracket", min(R2 - RLO**2, RHI**2 - R2))
    positive("norm split", min(LOW2 - N, N_H - LOW2, 1 - N_H))
    positive("pin pressure on all three sites", EPS - 4 * S * T)
    positive("sine-scale bracket", 1 - KAPPA**2 - Q(".999") ** 2)
    positive("X selector", 2 * S * Q(".07") - EPS)
    positive("Y longitudinal selector", 2 * S * Q(".04") * Q("1.999") - EPS)
    positive("Y transverse selector", 4 * S * KAPPA * Q(".26") - EPS)
    loss = max(S * T, S * Q(".07"), S * (Q(".04") + KAPPA * Q(".26")))
    positive("P bracket", min(K - loss - PLO * RHI, PHI * RLO - K))
    z2min = N_H - PHI**2 - Q(".27") ** 2 - Q(".04") ** 2
    positive("Z bracket", min(z2min - ZLO**2, ZHI**2 - N_H + PLO**2))
    for label, bound in {
        "same-side low pairs": (2 * S) ** 2,
        "high pairs": 4 * (PHI**2 + Q(".27") ** 2 + Q(".04") ** 2) + (ZHI - ZLO)**2,
        "high to wrong low side": N + N_H - 2 * (PLO * RLO - S * Q(".31")),
        "contact-high": 1 + N_H + Q(".54"),
        "contact-low": 1 + N + 2 * S,
    }.items():
        positive(label, D2 - bound)

    signed = {(1, 4): -1, (1, 5): 1, (2, 4): 1, (2, 5): -1}
    edges: set[tuple[int, int]] = set()
    for x, y in product(range(3), range(3, 6)):
        sq = 3 - MU - 2 * S**2 * KAPPA * signed.get((x, y), 0)
        require("admissible low pair", ok=sq <= DIAM2)
        if sq >= D2:
            edges.add((x, y))
    require("theta(1,3,3)", ok=edges == {
        (0, 3), (0, 4), (0, 5), (1, 3), (1, 4), (2, 3), (2, 5),
    })


def frame() -> None:
    """Verify the base and reversed open caps and the short-interface bound."""
    positive("low points residual", min(CUT - S - TAU * RHI, N - Q(".73")**2))
    positive("no low patch", Q(".97")**2 - N)
    xlo, xhi = LAM * ZLO - TAU * PHI, LAM * ZHI - TAU * PLO
    positive("X highs residual", CUT - Q(".07") - xhi + LAM * PLO / 2)
    positive("X highs avoid band and patches", min(xlo - Q(".53"), Q(".7") - xhi))
    positive("upper patch height", Q(3, 4) - (Q(".03") + LAM * ZHI + TAU * PHI)**2)
    positive("Y pin Z lower", N_H - T**2 - PHI**2 - Q(".676")**2)
    positive("Y pin in band", LAM * Q(".676") + TAU * PLO - Q(".7"))
    positive("Y selector Z cap", Q(".65")**2 - N_H + Q(".26")**2 + PLO**2)
    yhi = LAM * Q(".65") + TAU * PHI
    positive("Y selectors residual score", CUT - Q(".27") - yhi + LAM * PLO - TAU * ZHI)
    positive("Y selectors below band", Q(".7") - yhi)
    positive("reverse cap", xlo - Q(".27"))

    delta = Q(".063")
    positive("low antipodal sum", delta**2 - 4 * LOW2 + D2)
    positive("odd girth at least 29", 2 * (Q("1.73") - Q(".867")) - 27 * delta)
    positive("D and low radius brackets", min(D2 - Q("1.73")**2, Q(".867")**2 - LOW2))
    m = D2 - 1 - LOW2
    positive("opposite low sides cannot share pressure", m - 7 * delta)
    h = m - 6 * delta
    positive("same-side pressure independent", min(h, h**2 - LOW2 * (4 - D2)))


def hub() -> None:
    """Check the frame-or-isolation argument for the exterior hub."""
    wlo, whi, b, nlo, nhi, cosine = map(Q, (
        ".731", ".734", ".035", ".732", ".735", ".998",
    ))
    positive("norm from far", D2 - (1 + nlo)**2)
    positive("small transverse", nlo**2 - max((Q(".8") - 2 * b)**2 + b**2, Q(".4")**2))
    positive("W lower bound", nlo**2 - b**2 - wlo**2)
    positive("angle sine lower bound", 1 - cosine**2 - Q(".063")**2)
    positive("contact angle", wlo * (cosine / 2 + Q(".866") * Q(".063")) - Q(".4"))
    positive("contact norm cap", 2 * cosine * whi + nlo**2 - 2)
    positive("point norm cap", nhi**2 - whi**2 - b**2)
    positive("direction near contact", Q(".123")**2 - 2 + 2 * wlo * cosine / nhi)
    positive("far neighbor alignment", D2 - 1 - nhi**2 - 2 * nhi * Q(".993"))
    positive("far neighbor near contact", Q(".119")**2 - 2 + 2 * Q(".993"))
    positive("far neighbor strictly top", Q(".6") - 2 * (Q(".123") + Q(".119")))


def relations(lists: tuple[frozenset[int], ...]) -> tuple[set[tuple[int, int]], ...]:
    """Compute each endpoint relation directly from its actual lists."""
    paths = ((0, 3), (0, 4, 1, 3), (0, 5, 2, 3))
    return tuple({
        (c[0], c[-1]) for c in product(*(lists[v] for v in path))
        if all(x != y for x, y in pairwise(c))
    } for path in paths)


def masks(*, mutate: bool) -> None:
    """Replay the actual frozen and high-neighbour deletions."""
    # All X pins selected A; all Y pins frozen A. Each low sees one selector.
    missing = (B2, B0, B1, B2, B2 if mutate else B1, B0)
    lists = tuple(ALL - A - {c} for c in missing)
    r = relations(lists)
    require("each pair of paths extends", ok=all(a & b for a, b in combinations(r, 2)))
    require("no common choice", ok=not set.intersection(*r))
    require("exact excluded pairs", ok=r == (
        {(B0, B1), (B1, B0)},
        {(B0, B0), (B1, B1), (B1, B0)},
        {(B0, B0), (B1, B1), (B0, B1)},
    ))
    for i, choices in enumerate(lists):
        for extra in ALL - choices:
            relaxed = (*lists[:i], choices | {extra}, *lists[i+1:])
            require(
                "pin-deletion minimality",
                ok=bool(set.intersection(*relations(relaxed))),
            )
    repaired = relations((B - {B2},) * 6)
    require("same-cap recolouring", ok=(B0, B1) in set.intersection(*repaired))
    reversed_lists = (*lists[:3], *(ALL - {B2, c} for c in missing[3:]))
    require(
        "reverse-cap recolouring",
        ok=(B0, A0) in set.intersection(*relations(reversed_lists)),
    )


def main() -> None:
    """Check the fixture with no frame sampling or implicit assertions."""
    if argv[1:] not in ([], ["--mutate"]):
        fail("usage: branch.py [--mutate]")
    geometry()
    frame()
    hub()
    masks(mutate=bool(argv[1:]))
    print("OK: six-low theta; each pair but not all three paths extend")  # noqa: T201


if __name__ == "__main__":
    main()
