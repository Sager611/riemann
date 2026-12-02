# e1_urule.py NQ : fraction of Haar rotations Q fitting every cell of K_E1 (SINGULAR.md s6) into some U_k(Q)
# cells: apex cap(e1, 30 deg) (sampled), arcs A_w = {(-sin phi, cos phi w) : 0 <= phi <= 60 deg}, w in S^2 (sampled)
import numpy as np, sys, json
import urule as U
rng = np.random.default_rng(1); NQ = int(sys.argv[1])
def s2(n): d = rng.normal(size=(n, 3)); return d / np.linalg.norm(d, axis=1, keepdims=True)
W = s2(400); PH = np.radians(np.linspace(0, 60, 13))
ARCS = np.array([[np.r_[-np.sin(p), np.cos(p) * w] for p in PH] for w in W])     # 400 x 13 x 4
cap = []
for w in s2(300):
    for g in np.radians([0, 10, 20, 30]): cap.append(np.r_[np.cos(g), np.sin(g) * w])
CAP = np.array(cap)
def fits(P, Q):   # P: m x 4 points of one cell; fits iff all in some U_k(Q):  x in U_k(Q) <=> Q^T x in U_k
    Y = P @ Q
    return any(U.in_U(Y, k).all() for k in range(5))
good = 0; aligned = []
for t in range(NQ):
    Q = U.haar(rng)
    if not fits(CAP, Q): continue
    Y = ARCS.reshape(-1, 4) @ Q
    inU = np.stack([U.in_U(Y, k).reshape(len(W), len(PH)).all(1) for k in range(5)])   # 5 x 400
    if inU.any(0).all():
        good += 1
        aligned.append(float(np.degrees(np.arccos(np.max(-(U.V @ Q.T) @ np.r_[1, 0, 0, 0])))))
print(json.dumps({'NQ': NQ, 'good': good, 'frac': good / NQ, 'angle_e1_to_nearest_minus_Qv': sorted(aligned)[:20]}))
# aligned check: Q with -Q v_5 = e1
v5 = U.V[4]; e1 = np.r_[1.0, 0, 0, 0]
# rotation taking -v5 to e1 (Householder-type)
a = -v5; b = e1; vv = a - b; H = np.eye(4) - 2 * np.outer(vv, vv) / (vv @ vv)   # reflection a -> b (det -1)
for Q in [H, H @ np.diag([1, 1, 1, -1])]:
    Qr = Q  # x in U_k(Q) <=> Q^T x in U_k : need Q with Q(-v5) = e1
    ok_cap = fits(CAP, Qr); Y = ARCS.reshape(-1, 4) @ Qr
    ok_arcs = np.stack([U.in_U(Y, k).reshape(len(W), len(PH)).all(1) for k in range(5)]).any(0).all()
    print('aligned det', round(np.linalg.det(Qr)), 'Q(-v5)=e1', np.allclose(Qr @ a, b), 'cap', ok_cap, 'arcs', bool(ok_arcs))
