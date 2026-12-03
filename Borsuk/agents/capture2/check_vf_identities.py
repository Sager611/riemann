"""Float check of the exact identities used in vf_capture.py on random unbalanced unit chords (agent capture2)."""
import numpy as np
from scipy.linalg import sqrtm

G = (5 * np.eye(4) - np.ones((4, 4))) / 4
A = np.real(sqrtm(G))
rv2 = (4 - np.sqrt(6)) / 5
rho = np.sqrt(rv2)
sv = rho * np.array([1.0, 0, 0, 0]); tv = rho * np.sqrt(2 / 3) * np.array([0, 1.0, 1, 1])
dv = A @ (sv - tv); mv = A @ (sv + tv) / 2
pbv = rho * (1 + np.sqrt(6)) / 4; yv = rho * (3 - np.sqrt(6)) / 4
sig = np.array([1.0, -1, -1, -1])
e = np.array([1, -1 / 3, -1 / 3, -1 / 3])
rng = np.random.default_rng(5)
worst = {}
def upd(k, v):
    worst[k] = max(worst.get(k, 0.0), v)
for _ in range(20000):
    s = np.abs(rng.normal(0, 1, 4)) * rng.uniform(0, 1, 4)
    t = np.abs(rng.normal(0, 1, 4)) * rng.uniform(0, 1, 4)
    # impose sigma pattern
    s[0], t[0] = max(s[0], t[0]), min(s[0], t[0])
    for k in range(1, 4):
        s[k], t[k] = min(s[k], t[k]), max(s[k], t[k])
    sc = np.linalg.norm(A @ (s - t)); s /= sc; t /= sc
    x, y = A @ s, A @ t; u, m = x - y, (x + y) / 2
    p, q = s + t, s - t; mu = np.minimum(s, t)
    pb = p.mean(); po = p - pb
    yy = po[0]; zeta = po - yy * e; z = zeta @ zeta
    a = po @ po; b = s @ t; c = 0.8 * q.mean() ** 2; w = sig @ mu
    upd("a", abs(a - (4 / 3 * yy ** 2 + z)))
    upd("c", abs(c - 0.2 * (pb - yy + w) ** 2))
    upd("pb2", abs(pb ** 2 - (0.2 - a / 4 + b + c)))
    v = yy - w; D = 0.8 * v ** 2 + 16 / 25 - 0.8 * a + 3.2 * b
    upd("pbroot", abs(pb - (-v / 4 + 5 / 8 * np.sqrt(D))))
    phi = m @ u
    phimu = p @ G @ (sig * mu)
    upd("phi", abs(phi - (0.5 * (-pb ** 2 / 2 + 3 * pb * yy + 5 / 6 * yy ** 2 - 5 / 4 * z) - phimu)))
    upd("phimu_bound", max(0, abs(phimu) - np.sqrt(5) * np.linalg.norm(m) * mu.sum()))
    upd("slack", abs(4 * (m @ m) - 0.2 - (a + b + c)))
    Dl, et = pb - pbv, yy - yv
    upd("tau", abs(np.linalg.norm(m - mv) - 0.5 * np.sqrt(Dl ** 2 + 5 / 3 * et ** 2 + 1.25 * z)))
    om = np.sqrt((et - Dl) ** 2 / 4 + 5 / 3 * (1.5 * Dl + 0.5 * et) ** 2 + 1.25 * z) + np.sqrt(5) * mu.sum()
    upd("omega_bound", max(0, np.linalg.norm(u - dv) - om))
    upd("omega_exact_mu0", abs(np.linalg.norm(A @ (sig * (p - (sv + tv)))) - np.sqrt((et - Dl) ** 2 / 4 + 5 / 3 * (1.5 * Dl + 0.5 * et) ** 2 + 1.25 * z)))
    L = 0.5 * ((yv - pbv) * pb / 2 + (2.5 * pbv + 5 / 6 * yv) * yy)
    upd("L", abs(m @ dv - L))
    # M1 step 4: sum mu <= b/p2
    pmin = min(pb + yy, pb - yy / 3 - np.sqrt(2 * z / 3))
    upd("pmin_bound", max(0, pmin - p.min()))
    if pmin > 0:
        p2 = pmin - 2 * b / pmin
        if p2 > 0:
            upd("mubar", max(0, mu.sum() - b / p2))
print({k: f"{v:.2e}" for k, v in worst.items()})
print("dv unit:", np.linalg.norm(dv), "<mv,dv>:", mv @ dv, "|mv|^2:", mv @ mv, "rv2-1/4:", rv2 - 0.25)

