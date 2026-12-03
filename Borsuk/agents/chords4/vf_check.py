"""The end of the near-rigid capture regime (agent chords4; LAYER.md §12). NUMERICAL checks of an exact statement.

Exact: in the closed cell C_0 = cone(w_1..w_4) (<w_a,w_b> = -1/4) the vertex ray w_a and the centroid ray of the opposite facet,
v_0 - w_a, make the angle theta_vf with cos(theta_vf) = -sqrt6/4; at radius R their points are 2R sin(theta_vf/2) apart, = 1 at
R^2 = r_vf = (4 - sqrt6)/5 = 0.310102. Such a chord has sigma = sign(s - t) = (+,-,-,-): sum(sigma) != 0, so M1's Lemma C (every unit
chord of the cell is near one of the 3 balanced rigid chords) is FALSE for r >= r_vf.
Check 1 (SLSQP): the longest UNBALANCED chord of C_0 ∩ B(0,R) (cone coordinates s, t of x = As, y = At with s_1 >= t_1 and
s_b <= t_b for b = 2,3,4) has length 2R sin(theta_vf/2), i.e. the vertex-facet pair is the first unbalanced unit chord.
Check 2: E_1 of a hub (star) X = {p} ∪ (S(p,1) ∩ B(0,R)), |p| = R, over the WHOLE sphere of hub positions, split by the type of the
nearest cell feature (edge midpoint vs vertex) — the vertex-facet family switches on at r_vf.
Usage: uv run --no-project --with numpy --with scipy python vf_check.py N
"""
from __future__ import annotations

import sys

import numpy as np
from scipy.optimize import minimize

from struct_exp import NN, W, star_good

A = W.T                                                    # columns w_a
G = A.T @ A


def check1() -> None:
    rng = np.random.default_rng(2)
    best = 0.0
    for _ in range(300):
        z0 = rng.random(8) * 0.4
        cons = [{"type": "ineq", "fun": lambda z, k=k: z[k]} for k in range(8)]
        cons += [{"type": "ineq", "fun": lambda z: z[0] - z[4]}]
        cons += [{"type": "ineq", "fun": lambda z, b=b: z[4 + b] - z[b]} for b in (1, 2, 3)]
        cons += [{"type": "ineq", "fun": lambda z: 1.0 - z[:4] @ G @ z[:4]}, {"type": "ineq", "fun": lambda z: 1.0 - z[4:] @ G @ z[4:]}]
        res = minimize(lambda z: -((z[:4] - z[4:]) @ G @ (z[:4] - z[4:])), z0, constraints=cons, method="SLSQP",
                       options={"maxiter": 500, "ftol": 1e-14})
        z = res.x
        if min(z) >= -1e-9 and z[:4] @ G @ z[:4] <= 1 + 1e-9 and z[4:] @ G @ z[4:] <= 1 + 1e-9 and z[0] >= z[4] - 1e-9 \
                and all(z[4 + b] >= z[b] - 1e-9 for b in (1, 2, 3)):
            best = max(best, float(np.sqrt((z[:4] - z[4:]) @ G @ (z[:4] - z[4:]))))
    theta = np.arccos(-np.sqrt(6) / 4)
    print(f"[check1] longest unbalanced chord of C_0 ∩ B(0,1): {best:.6f};  2 sin(theta_vf/2) = {2 * np.sin(theta / 2):.6f};  "
          f"r_vf = (4 - sqrt6)/5 = {(4 - np.sqrt(6)) / 5:.6f}")


def check2(n: int) -> None:
    rng = np.random.default_rng(9)
    verts = W / np.linalg.norm(W, axis=1, keepdims=True)
    edges = []
    for a in range(4):
        for b in range(a + 1, 4):
            e = W[a] + W[b]
            edges.append(e / np.linalg.norm(e))
    edges = np.array(edges)
    rvf = (4 - np.sqrt(6)) / 5
    print("[check2] hub (star) E_1 over the whole sphere of hub positions, split by nearest feature (edge midpoint / vertex)")
    for r in (0.304, 0.308, 0.31, 0.312, 0.316, 0.32, 0.325, 1 / 3):
        z = rng.normal(size=(n, 4))
        z /= np.linalg.norm(z, axis=1, keepdims=True)
        pp = np.sqrt(r) * z
        good = star_good(pp, r)
        de = (z @ edges.T).max(axis=1)
        dv = (z @ verts.T).max(axis=1)
        at_vertex = dv > de
        Ev = 5 * (good & at_vertex).mean()
        Ee = 5 * (good & ~at_vertex).mean()
        extra = f"  E_vertex/(r - r_vf)^1.5 = {Ev / (r - rvf) ** 1.5:.3f}" if r > rvf else ""
        print(f"  r = {r:.4f}: E_edge = {Ee:.3e}  E_vertex = {Ev:.3e}{extra}", flush=True)


if __name__ == "__main__":
    check1()
    check2(int(sys.argv[1]))
