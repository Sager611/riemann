"""local_capture.py (NUMERICAL): per-direction capture probability P_K(capture via sigma | d*) for local constant-width fields,
to compare with Theorem L*'s psi_r(phi(d*), |m_K(d*)|) (union over ALL chords). Field: phi(u) = <c,u> + 1/2 u^T B u on S^3 (local model
near d*), m(u) = grad_S phi + phi u, chord ends x = m + u/2, y = m - u/2. Frame: Q maps d_sigma -> d*, random on the rest (SO(3)).
Capture test (Lemma J): exists u near d*: Q^-1 x, Q^-1 y in C0 ∩ B(0,R) with sigma admissible; decided by maximising
min(cone coords, ball slack) over u (Nelder-Mead from several starts).  Usage: python local_capture.py r field N"""
import sys
import numpy as np
from scipy.optimize import minimize
from jc import A, AI, DSIG, M0, V0, S0, SIG

r, field, N = float(sys.argv[1]), sys.argv[2], int(sys.argv[3])
delta = r - 0.3
rng = np.random.default_rng(23)


def frame_to(d):
    """rotation Q0 with Q0 d_sigma = d (Householder)."""
    a, b = DSIG, d
    v = a - b
    if np.linalg.norm(v) < 1e-12:
        return np.eye(4)
    v /= np.linalg.norm(v)
    return np.eye(4) - 2 * np.outer(v, v)


def field_setup():
    # world frame: d* = e4-ish; choose c along e1 (normal of the zero set), sheets through d*
    dstar = np.array([0, 0, 0, 1.0])
    if field.startswith("sigma"):
        kappa = float(field.split("_")[1])
        cn = np.sqrt(0.05 + kappa * delta)
        return dstar, cn * np.array([1.0, 0, 0, 0]), np.zeros((4, 4))
    if field.startswith("lenz"):
        kappa, amp = float(field.split("_")[1]), float(field.split("_")[2])
        cn = np.sqrt(0.05 + kappa * delta)
        B = np.zeros((4, 4))
        B[1, 1], B[2, 2] = amp, -amp
        return dstar, cn * np.array([1.0, 0, 0, 0]), B
    raise ValueError(field)


DST, C, B = field_setup()


def m_of(u):
    phi = C @ u + 0.5 * u @ B @ u
    g = C + B @ u
    gs = g - (g @ u) * u
    return gs + phi * u, phi


def score(uu, Qi):
    u = uu / np.linalg.norm(uu)
    m, _ = m_of(u)
    x, y = Qi @ (m + u / 2), Qi @ (m - u / 2)
    s, t = AI @ x, AI @ y
    sg = SIG * (s - t)
    return min(s.min(), t.min(), sg.min(), r - x @ x, r - y @ y)


hits = 0
for k in range(N):
    Qr = np.linalg.qr(rng.normal(size=(3, 3)))[0]
    R3 = np.eye(4)
    # random rotation of the frame fixing d_sigma: act on the orthogonal complement of d_sigma
    basis = np.linalg.qr(np.column_stack([DSIG, rng.normal(size=(4, 3))]))[0]
    Bp = basis[:, 1:]
    Rfix = np.outer(DSIG, DSIG) + Bp @ Qr @ Bp.T
    Q = frame_to(DST) @ Rfix
    Qi = Q.T
    best = -1.0
    for st in range(4):
        u0 = DST + 0.12 * rng.normal(size=4) * (st > 0)
        res = minimize(lambda uu: -score(uu, Qi), u0, method="Nelder-Mead", options={"xatol": 1e-7, "fatol": 1e-9, "maxiter": 800})
        best = max(best, -res.fun)
        if best >= -1e-10:
            break
    hits += best >= -1e-10
m_d, phi_d = m_of(DST)
print(f"r={r} field={field}: phi(d*)={phi_d:+.4f} |m(d*)|={np.linalg.norm(m_d):.4f}  P(capture|d*) = {hits/N:.4f} ± {np.sqrt(hits)/N:.4f}  (N={N})")

