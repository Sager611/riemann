"""Exact fixtures for the endpoint and ordered-table interface."""
from pathlib import Path
import runpy
import sys

audit = runpy.run_path(str(Path(sys.argv[1]) / "audit.py"))
_, tiles = audit["load"]()
D: int = audit["D"]
inf: int = audit["INF"]
for north, south, boxes in tiles:
    for rows in (north, south):
        assert all(x == inf or abs(x) < inf for pair in rows for x in pair)
    assert all(-D <= a <= b <= D and 0 < s <= D//2 for a, b, s in boxes)

# At R²=1/3, phi=0, beta=pi/3, x=R*q, x'=R*w'.
# Normalizing the segment from w to q yields w'·q=-1/2 by continuity.
for q, w, ties in (
    ((4, 3, 3, -5, -5), (4, -5, -5, 3, 3), 1),
    ((2, 2, 2, -3, -3), (2, -3, -3, 2, 2), 3),
):
    assert sum(q) == sum(w) == 0
    assert q[0] == max(q) and q.count(q[0]) == ties and w[0] == max(w)
    assert all(x < q[0] or y < w[0] for x, y in zip(q[1:], w[1:]))
    n = sum(x*x for x in q)
    assert n == sum(x*x for x in w)
    assert 2*sum(x*y for x, y in zip(q, w)) < -n
# Untagged infinity would force y_0=y_1=y_2 on the tie fixture.
# Sum and orthogonality then imply y_0=0 and y_3+y_4=0,
# contradicting z_3+z_4 <= v*(delta_3+delta_4)<0 for every tile-8 north row.
q_tie = (2, 2, 2, -3, -3)
assert q_tie[0] == q_tie[1] == q_tie[2] > q_tie[3] == q_tie[4]
north = tiles[7][0]
assert all(v < 0 for _, v in north)
u, v = north[0]
assert u == inf and 3*v*v <= D*D  # v >= -1/sqrt(3)
print("endpoint fixtures pass: ordered v<0 and finite-infinity exclusions are false")
