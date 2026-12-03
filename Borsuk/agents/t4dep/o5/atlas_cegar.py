"""atlas_cegar.py (agent t4dep, Open5 scope): CEGAR for a FINITE ATLAS of regular simplex fans with offsets (apex) chosen per K.
Certification route this tests: by Theorem KKM (open5/KKM.md) an atlas of m frames fails on K at level T iff K contains, for every
frame, a 10-point blocking set (one far pair per cell at a common offset): a finite witness of <= 10m points (unlike fans with a free
rotation, Theorem NW).  Adversary: open5's kkm_atlas.run (SLSQP joint blocking of all m frames, multi-start; numerical LOWER bound on
the atlas threshold tau_m).  Learner: best fan (rotation + apex) on the adversary's union set W (random search + Nelder-Mead); its
rotation joins the atlas.  Logs one JSON line per round.
DECISION (named before running): tau_m <= 0.97 for some m <= 10 at a configuration where every single frame is blocked => the finite
atlas route is viable there (fund certification of joint-blocking infeasibility); tau_m >= 0.99 at m = 10 => park the finite-atlas route.
Usage: atlas_cegar.py CONF.json MMAX NSTART SEED OUT_PREFIX [FIRST=al]"""
import sys, os, json, time
import numpy as np
from scipy.linalg import expm
from scipy.optimize import minimize
from fractions import Fraction as Fr
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, 'ext')); sys.path.insert(0, HERE)
import kkm_atlas, kkm_block
from geom5 import simplex_dirs
import blockers
U = simplex_dirs(); iu = np.triu_indices(4, 1)


def load_conf(path):
    if path.startswith('free:'): return np.zeros((0, 4)), float(Fr(path[5:]))   # contact-free: every set of diameter <= 1 in B(0, sqrt r)
    J = json.load(open(path))
    if 'contacts' in J: C = [[Fr(t) for t in p] for p in J['contacts']]
    else: C = [[Fr(t) for t in p] for p in J['contacts5']]
    P = blockers._fl(C, len(C[0])); return P, float(Fr(J['R']))


def rot(p):
    A = np.zeros((4, 4)); A[iu] = p; return expm(A - A.T)


def best_fan(X, rng, nrand=20000, nnm=16):
    G = X @ X.T; n2 = np.diag(G); D = np.sqrt(np.maximum(n2[:, None] + n2[None] - 2 * G, 0))
    I, J = np.nonzero(np.triu(D >= 0.5, 1)); d = D[I, J]; o = np.argsort(-d); I, J, d = I[o], J[o], d[o]
    def val(p):
        lab = np.argmax((X - p[6:10]) @ (U @ rot(p[:6]).T).T, 1); same = lab[I] == lab[J]; k = np.argmax(same)
        return float(d[k]) if same[k] else 0.5
    cand = sorted(((val(p), p) for p in (np.r_[rng.normal(size=6) * 2, rng.normal(size=4) * 0.05] for _ in range(nrand))), key=lambda t: t[0])
    best = cand[0]
    for v0, p0 in cand[:nnm]:
        r_ = minimize(val, p0, method='Nelder-Mead', options={'maxiter': 3000, 'xatol': 1e-7, 'fatol': 1e-8})
        if r_.fun < best[0]: best = (r_.fun, r_.x)
    return best[0], U @ rot(best[1][:6]).T, best[1]


if __name__ == '__main__':
    P, r = load_conf(sys.argv[1]); MMAX = int(sys.argv[2]); NST = int(sys.argv[3]); seed = int(sys.argv[4]); OUT = sys.argv[5]
    first = sys.argv[6] if len(sys.argv) > 6 else 'al'
    rng = np.random.default_rng(seed); Vs = [kkm_block.frame(P, first if len(P) else 'rot:%d' % seed)]; log = open(OUT + '.jsonl', 'a'); t0 = time.time()
    for m in range(1, MMAX + 1):
        tau, B, X = kkm_atlas.run(P, r, Vs, rng, NST, gamma=1e-4, maxiter=300)
        rec = {'conf': os.path.basename(sys.argv[1]).replace('/', '_'), 'r': round(r, 6), 'm': m, 'tau': round(tau, 6), 'sec': round(time.time() - t0, 1)}
        if X is None:
            rec['note'] = 'adversary found no feasible joint blocking set'; print(json.dumps(rec), flush=True); log.write(json.dumps(rec) + '\n'); break
        W = np.vstack([P, X]); v, Vnew, pbest = best_fan(W, rng)
        rec.update(learner=round(v, 6), nW=len(W))
        np.save(OUT + '_W%02d.npy' % m, W)
        print(json.dumps(rec), flush=True); log.write(json.dumps(rec) + '\n'); log.flush()
        Vs.append(Vnew)
        json.dump({'frames': [V.tolist() for V in Vs], 'conf': sys.argv[1]}, open(OUT + '_frames.json', 'w'))
