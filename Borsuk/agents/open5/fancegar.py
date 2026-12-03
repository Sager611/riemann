"""fancegar.py — CEGAR for fans chosen per K (rotation + apex) with the exact KKM attacker (agent open5). NUMERICAL.
Defender: sample NQ Haar rotations (+ the previous winners); for each, search an apex with every cell clean at level T (freeapex depth search).
A rotation with a clean apex wins the round. Attacker: add an admissible blocking set (<= 10 points, kkm_block.solve with the current X as
fixed compatible points) for the winning rotation; by Theorem KKM this blocks that rotation for EVERY apex (and nearby rotations).
Stops when no sampled rotation has a clean apex (X blocks all sampled fans: confirm with more rotations) or after MAXR rounds, or when the
attacker fails twice in a row on winning rotations. Logs one JSON line per round; saves X.
Usage: fancegar.py CONF.json T MAXR NQ SEED OUT_PREFIX"""
import numpy as np, sys, os, json, time
from scipy.optimize import minimize
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from kkm_block import load, solve
from geom5 import simplex_dirs
P, r = load(sys.argv[1]); T = float(sys.argv[2]); MAXR = int(sys.argv[3]); NQ = int(sys.argv[4]); seed = int(sys.argv[5]); OUT = sys.argv[6]
AST = int(os.environ.get('FC_ATTACK_STARTS', '8')); PAT = int(os.environ.get('FC_PATIENCE', '3'))
rng = np.random.default_rng(seed); U = simplex_dirs()
def haar():
    M = rng.normal(size=(4, 4)); Q, R_ = np.linalg.qr(M); return Q * np.sign(np.diag(R_))
def depth(S, b, I, J):
    Sb = S + b; c = np.argmax(Sb, 1); top = Sb[np.arange(len(Sb)), c]
    Sb2 = Sb.copy(); Sb2[np.arange(len(Sb)), c] = -np.inf; marg = top - Sb2.max(1)
    same = c[I] == c[J]
    if not same.any(): return -1.0
    return float(np.minimum(marg[I], marg[J])[same].max())
def clean_apex(X, V, I, J):
    S = X @ V.T
    if depth(S, np.zeros(5), I, J) < 0: return True
    for st in range(3):
        x0 = np.zeros(4) if st == 0 else rng.normal(scale=0.03, size=4)
        res = minimize(lambda z: depth(S, np.r_[0.0, z], I, J), x0, method='Nelder-Mead',
                       options={'maxfev': 300, 'xatol': 1e-7, 'fatol': 1e-10, 'initial_simplex': x0 + 0.02 * np.vstack([np.zeros(4), np.eye(4)])})
        if res.fun < 0: return True
    return False
X = P.copy(); winners = []; fails = 0; t0 = time.time(); log = open(OUT + '.jsonl', 'w')
for rnd in range(MAXR):
    G = X @ X.T; nx = np.diag(G); D2 = nx[:, None] + nx[None] - 2 * G; I, J = np.nonzero(np.triu(D2 >= T * T, 1))
    cands = winners[-20:] + [haar() for _ in range(NQ)]
    win = None; ntest = 0
    for Q in cands:
        ntest += 1
        if clean_apex(X, U @ Q.T, I, J): win = Q; break
    if win is None:
        rec = {'round': rnd, 'n': len(X), 'status': 'BLOCKED_SAMPLED', 'tested': ntest, 'sec': round(time.time() - t0)}
        log.write(json.dumps(rec) + '\n'); log.flush(); print(json.dumps(rec), flush=True); break
    if fails == 0 or not winners or win is not winners[-1]: winners.append(win)
    tau, b, Xb = solve(P, r, U @ win.T, rng, AST, maxiter=300, eps_in=1e-6, fixed=X[5:])
    ok = Xb is not None and tau >= T - 1e-9
    if ok:
        X = np.vstack([X, Xb]); fails = 0
    else:
        fails += 1
    rec = {'round': rnd, 'n': len(X), 'tested': ntest, 'attack_tau': round(float(tau), 5), 'added': bool(ok), 'sec': round(time.time() - t0)}
    log.write(json.dumps(rec) + '\n'); log.flush()
    if rnd % 10 == 0: print(json.dumps(rec), flush=True)
    if fails >= PAT:
        rec = {'round': rnd, 'n': len(X), 'status': 'ATTACKER_STUCK', 'sec': round(time.time() - t0)}
        log.write(json.dumps(rec) + '\n'); print(json.dumps(rec), flush=True); break
np.save(OUT + '_X.npy', X)
