# Print one feasible contact configuration (P4 [, P5]) for u (ABPR descent constraints), as JSON, or {} if none found.
import numpy as np, sys, json
sys.path.insert(0, 'Borsuk/code')
from p5_T import H_params
from p6_survey import d2
u = json.loads(sys.argv[1]); d0 = int(sys.argv[2]); seed = int(sys.argv[3]); rng = np.random.default_rng(seed)
rho, P = H_params(u); R = np.sqrt(rho)
def aff_dist(pt, pts):
    A = (pts[1:] - pts[0]).T; x, *_ = np.linalg.lstsq(A, pt - pts[0], rcond=None); return float(np.linalg.norm(A @ x + pts[0] - pt)), A @ x + pts[0]
def ok5(Q):
    if np.any(d2(Q, Q) > 1 + 1e-12) or np.any(Q[:, 3] > 0.5): return False
    M = np.vstack([Q.T, np.ones(5)])
    try: th = np.linalg.solve(M, np.r_[0, 0, 0, 0, 1.0])
    except np.linalg.LinAlgError: return False
    if np.any(th <= 0): return False
    hs = [aff_dist(np.zeros(4), np.delete(Q, j, 0))[0] for j in range(5)]
    if hs[4] > min(hs) + 1e-12: return False
    hF, cF = aff_dist(np.zeros(4), Q[:4]); gs = [aff_dist(cF, np.delete(Q[:4], k, 0))[0] for k in range(4)]
    return gs[3] <= min(gs) + 1e-12
def ok4(Q):
    if np.any(d2(Q, Q) > 1 + 1e-12) or abs(Q[3, 3]) > 1e-9: return False
    M = np.vstack([Q[:, :3].T, np.ones(4)])
    try: th = np.linalg.solve(M, np.r_[0, 0, 0, 1.0])
    except np.linalg.LinAlgError: return False
    if np.any(th <= 0): return False
    hs = [aff_dist(np.zeros(4), np.delete(Q, j, 0))[0] for j in range(4)]
    return hs[3] <= min(hs) + 1e-12
sph = lambda y: R * y / np.linalg.norm(y)
ok = ok5 if d0 == 4 else ok4; k = 2 if d0 == 4 else 1
cur = None
for tr in range(1_500_000):
    Y = rng.normal(size=(k, 4))
    if d0 == 3: Y[:, 3] = 0
    Y = np.array([sph(y) for y in Y])
    if ok(np.vstack([P, Y])): cur = Y; break
if cur is None: print('{}'); sys.exit()
s = 0.05
for it in range(400):   # random walk to decorrelate
    Z = cur + s * rng.normal(size=cur.shape)
    if d0 == 3: Z[:, 3] = 0
    Z = np.array([sph(z) for z in Z])
    if ok(np.vstack([P, Z])): cur = Z
print(json.dumps({'rho': float(rho), 'extra': cur.tolist()}))
