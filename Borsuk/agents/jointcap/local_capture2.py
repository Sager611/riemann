"""local_capture2.py (NUMERICAL): per-direction capture probability P_K(capture via sigma | d*) for local fields (as
local_capture.py) with a vectorised grid search over chord directions u near d* + Nelder-Mead refinement (faster, fewer misses).
Fields: sigma_<kappa> (phi = <c,u>), lenz_<kappa>_<amp> (phi = <c,u> + amp/2 (u_2^2 - u_3^2)), hub_<rr> (phi = <p,u> - 1/2 near p̂,
|p|^2 = rr*r), each with d* placed at a prescribed level s via a rotation.  Usage: python local_capture2.py r field s N"""
import sys
import numpy as np
from scipy.optimize import minimize
from jc import A, AI, DSIG, SIG

r, field, s_target, N = float(sys.argv[1]), sys.argv[2], float(sys.argv[3]), int(sys.argv[4])
delta = r - 0.3
rng = np.random.default_rng(31)
parts = field.split("_")
kind = parts[0]
if kind in ("sigma", "lenz"):
    cn = np.sqrt(0.05 + float(parts[1]) * delta)
    C = cn * np.array([1.0, 0, 0, 0])
    B = np.zeros((4, 4))
    if kind == "lenz":
        amp = float(parts[2])
        B[1, 1], B[2, 2] = amp, -amp
    # d* with <c,d*> = s_target, in the (e1, e4) plane
    sa = s_target / cn
    DST = np.array([sa, 0, 0, np.sqrt(1 - sa * sa)])
elif kind == "hub":
    pr = np.sqrt(float(parts[1]) * r)
    P = pr * np.array([1.0, 0, 0, 0])
    ca = (0.5 + s_target) / pr          # <p, d*> - 1/2 = s
    DST = np.array([ca, 0, 0, np.sqrt(1 - ca * ca)])
else:
    raise ValueError(field)


def m_of(U):
    """U: (n,4) unit rows -> midpoints (n,4), phi (n,)"""
    if kind in ("sigma", "lenz"):
        phi = U @ C + 0.5 * np.einsum("ni,ij,nj->n", U, B, U)
        g = C[None, :] + U @ B
    else:
        phi = U @ P - 0.5
        g = np.broadcast_to(P, U.shape)
    gs = g - np.einsum("ni,ni->n", g, U)[:, None] * U
    return gs + phi[:, None] * U, phi


def frame_to(d):
    v = DSIG - d
    if np.linalg.norm(v) < 1e-12:
        return np.eye(4)
    v /= np.linalg.norm(v)
    return np.eye(4) - 2 * np.outer(v, v)


# tangent basis at DST
Tb = np.linalg.qr(np.column_stack([DST, np.eye(4)]))[0][:, 1:4]
grid1 = np.linspace(-0.32, 0.32, 17)
GU = np.array([[a, b, c] for a in grid1 for b in grid1 for c in grid1])
GU = GU[np.linalg.norm(GU, axis=1) <= 0.33]
UG = DST[None, :] + GU @ Tb.T
UG /= np.linalg.norm(UG, axis=1, keepdims=True)
MG, PHG = m_of(UG)
valid = (np.einsum("ni,ni->n", MG, MG) + 0.25 + np.abs(PHG)) <= r + 1e-12      # chord ends inside B(0,R)


def scores(U, M, Qi):
    X = (M + U / 2) @ Qi.T
    Y = (M - U / 2) @ Qi.T
    S = X @ AI.T
    T = Y @ AI.T
    sg = (S - T) * SIG[None, :]
    return np.minimum.reduce([S.min(1), T.min(1), sg.min(1), r - np.einsum("ni,ni->n", X, X), r - np.einsum("ni,ni->n", Y, Y)])


def score1(cc, Qi):
    u = DST + Tb @ cc
    u /= np.linalg.norm(u)
    M, _ = m_of(u[None, :])
    return scores(u[None, :], M, Qi)[0]


hits = 0
for k in range(N):
    Qr = np.linalg.qr(rng.normal(size=(3, 3)))[0]
    basis = np.linalg.qr(np.column_stack([DSIG, rng.normal(size=(4, 3))]))[0]
    Bp = basis[:, 1:]
    Q = frame_to(DST) @ (np.outer(DSIG, DSIG) + Bp @ Qr @ Bp.T)
    Qi = Q.T
    sc = np.where(valid, scores(UG, MG, Qi), -1.0)
    j = int(np.argmax(sc))
    best = sc[j]
    if best < -1e-10:
        for cc0 in [GU[j], GU[np.argsort(sc)[-2]]]:
            res = minimize(lambda cc: -score1(cc, Qi), cc0, method="Nelder-Mead", options={"xatol": 1e-8, "fatol": 1e-11, "maxiter": 600})
            best = max(best, -res.fun)
            if best >= -1e-10:
                break
    hits += best >= -1e-10
M0d, ph0 = m_of(DST[None, :])
print(f"r={r} field={field} s={s_target:+.4f}: phi(d*)={ph0[0]:+.4f} |m(d*)|={np.linalg.norm(M0d):.4f} P(capture|d*) = {hits/N:.4f} ± {np.sqrt(hits)/N:.4f} (N={N})", flush=True)

