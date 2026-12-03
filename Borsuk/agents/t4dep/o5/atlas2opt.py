"""atlas2opt.py (agent t4dep, Open5 scope): best 2-frame atlas {U, U R} (U = Procrustes-aligned frame, apex per K) at a configuration:
random search over the relative rotation R (Haar), adversary = open5's kkm_atlas joint blocking (NST starts) -> tau_2(R); the 6 best R
are re-attacked with 4*NST starts.  NUMERICAL (tau = best joint blocker found = lower bound of the 2-atlas threshold).
DECISION (named before running): min_R tau_2 <= 0.97 => a 2-frame rule is a candidate (simplest rule beyond 10-point witnesses; the
analytic target could be a 2-frame theorem); min_R tau_2 >= 0.99 => 2-frame rules dead there, atlases need >= 3 frames.
Usage: atlas2opt.py CONF.json NR NST SEED OUT.jsonl"""
import sys, os, json, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, 'ext')); sys.path.insert(0, HERE)
import kkm_atlas, kkm_block
from atlas_cegar import load_conf
P, r = load_conf(sys.argv[1]); NR = int(sys.argv[2]); NST = int(sys.argv[3]); seed = int(sys.argv[4]); OUT = sys.argv[5]
rng = np.random.default_rng(seed); U = kkm_block.frame(P, 'al'); fo = open(OUT, 'a'); res = []; t0 = time.time()
def haar():
    M = rng.normal(size=(4, 4)); Q, R_ = np.linalg.qr(M); Q = Q * np.sign(np.diag(R_))
    if np.linalg.det(Q) < 0: Q[:, 0] = -Q[:, 0]
    return Q
for k in range(NR):
    Rm = haar(); tau = kkm_atlas.run(P, r, [U, U @ Rm], rng, NST, gamma=1e-4, maxiter=300)[0]
    res.append((tau, Rm)); rec = {'conf': os.path.basename(sys.argv[1]), 'k': k, 'tau2': round(tau, 6), 'sec': round(time.time() - t0)}
    fo.write(json.dumps(rec) + '\n'); fo.flush()
res.sort(key=lambda t: t[0])
for tau, Rm in res[:6]:
    tau4 = kkm_atlas.run(P, r, [U, U @ Rm], rng, 4 * NST, gamma=1e-4, maxiter=300)[0]
    rec = {'conf': os.path.basename(sys.argv[1]), 'recheck': True, 'tau2_first': round(tau, 6), 'tau2_recheck': round(max(tau, tau4), 6),
           'R': Rm.tolist(), 'sec': round(time.time() - t0)}
    fo.write(json.dumps(rec) + '\n'); fo.flush(); print(json.dumps({k: v for k, v in rec.items() if k != 'R'}), flush=True)
