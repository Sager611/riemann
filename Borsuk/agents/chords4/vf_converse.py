"""Certified converse of Proposition VF (agent chords4; LAYER.md §12).
Claim: every chord (x, y) of the closed cell C_0 ∩ B(0,1), x = A s, y = A t (s, t >= 0, |As|, |At| <= 1), whose difference
q = s - t lies in the closed pattern region {q_1 >= 0, q_2, q_3, q_4 <= 0}, has |x - y|^2 <= (2 + sqrt6/2)(1 + ETA).
(Every unit chord with sum(sigma) = +-2 lies in this region up to orientation and a permutation of the vertices — a symmetry of the
cell; sum(sigma) = +-4 chords have |x - y|^2 <= (9/5)R^2 < 1 for R^2 < 5/9.) Hence for R^2 < 1/((2 + sqrt6/2)(1 + ETA)) every unit chord
of a closed cell inside B(0,R) is balanced (sum sigma = 0).
|Az|^2 = (5|z|^2 - (sum z)^2)/4. Depth-first interval verification over s, t in [0, 2]^4 (|As| <= 1 forces |s| <= 2).
Usage: uv run --no-project python vf_converse.py ETA_NUM ETA_DEN
"""
from __future__ import annotations

import sys

from iv import I


def gnorm2(z):
    sq = z[0].sq() + z[1].sq() + z[2].sq() + z[3].sq()
    sm = z[0] + z[1] + z[2] + z[3]
    return (5 * sq - sm.sq()) * I.exact(1, 4)


def main() -> None:
    eta = I.exact(int(sys.argv[1]), int(sys.argv[2]))
    bound = ((2 + I.exact(6).sqrt() * I.exact(1, 2)) * (1 + eta)).lo      # certify |x - y|^2 <= bound (bound rounded down)
    root = ((0.0, 2.0),) * 8
    stack = [root]
    n = 0
    while stack:
        box = stack.pop()
        n += 1
        if n % 2000000 == 0:
            print(f"  ... {n} boxes, stack {len(stack)}", flush=True)
        s = [I(*box[k]) for k in range(4)]
        t = [I(*box[4 + k]) for k in range(4)]
        q = [s[k] - t[k] for k in range(4)]
        if q[0].hi < 0.0 or any(q[k].lo > 0.0 for k in (1, 2, 3)):
            continue                                       # pattern impossible in the box
        if gnorm2(s).lo > 1.0 or gnorm2(t).lo > 1.0:
            continue                                       # outside the unit ball
        if gnorm2(q).hi <= bound:
            continue
        w = max(hi - lo for lo, hi in box)
        if w < 1e-7:
            print(f"FAILED at box {box}: |x-y|^2 in {gnorm2(q)}")
            return
        k = max(range(8), key=lambda i: box[i][1] - box[i][0])
        lo, hi = box[k]
        mid = (lo + hi) / 2
        b1 = list(box)
        b2 = list(box)
        b1[k] = (lo, mid)
        b2[k] = (mid, hi)
        stack.append(tuple(b1))
        stack.append(tuple(b2))
    print(f"CERTIFIED ({n} boxes): |x - y|^2 <= {bound:.9f} = (2 + sqrt6/2)(1 + eta) on the closed unbalanced pattern region; every unit\n"
          f"chord of a closed cell inside B(0,R) is balanced for R^2 < {1 / bound:.9f}  (r_vf = {(4 - 6 ** 0.5) / 5:.9f}).")


if __name__ == "__main__":
    main()
