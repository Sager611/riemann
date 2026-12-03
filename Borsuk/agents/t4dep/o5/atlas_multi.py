"""atlas_multi.py (agent t4dep, Open5 scope, E7): CEGAR for ONE RELATIVE fan atlas uniform over several five-contact configurations.
Atlas = rotations M_j applied to the Procrustes-aligned frame U(P) (contact-determined frames U(P) M_j, apex per K).  Each round: the joint
KKM adversary (open5's kkm_atlas, NST starts) at every configuration (multiprocessing pool) -> tau(P); at the worst configuration P*,
the learner (best fan on the adversary's union set) gives a frame V; M_new = U(P*)^+ V joins the atlas.  Starts from a frames json.
DECISION (named before running): max_P tau <= 0.97 with m <= 16 => an explicit configuration-uniform candidate rule (fund an analytic or
new-exact proof attempt for it); max tau >= 0.98 at m = 16 => no small uniform atlas, atlases must vary with the configuration.
Usage: atlas_multi.py START_CONF.json START_FRAMES.json M0 MMAX NST NPROC SEED OUT_PREFIX CONF1.json [CONF2.json ...]"""
import sys, os, json, time
import numpy as np
from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, 'ext')); sys.path.insert(0, HERE)
import kkm_atlas, kkm_block
from atlas_cegar import load_conf, best_fan


def attack(args):
    conf, Ms, nst, seed = args
    P, r = load_conf(conf); U = kkm_block.frame(P, 'al'); Vs = [U @ M for M in Ms]
    tau, B, X = kkm_atlas.run(P, r, Vs, np.random.default_rng(seed), nst, gamma=1e-4, maxiter=300)
    return conf, tau, (None if X is None else X.tolist())


if __name__ == '__main__':
    Ps, rs = load_conf(sys.argv[1]); F = json.load(open(sys.argv[2])); M0 = int(sys.argv[3]); MMAX = int(sys.argv[4]); NST = int(sys.argv[5])
    NPROC = int(sys.argv[6]); seed = int(sys.argv[7]); OUT = sys.argv[8]; CONFS = sys.argv[9:]
    U0 = kkm_block.frame(Ps, 'al'); Ms = [np.linalg.pinv(U0) @ np.array(V) for V in F['frames'][:M0]]
    rng = np.random.default_rng(seed); log = open(OUT + '.jsonl', 'a'); t0 = time.time()
    with Pool(NPROC) as pool:
        for rd in range(MMAX - M0 + 1):
            res = pool.map(attack, [(c, Ms, NST, seed * 100 + rd * 10 + i) for i, c in enumerate(CONFS)])
            taus = {os.path.basename(c): round(t, 6) for c, t, _ in res}; worst = max(res, key=lambda t: t[1])
            rec = {'round': rd, 'm': len(Ms), 'max_tau': round(worst[1], 6), 'worst': os.path.basename(worst[0]), 'taus': taus, 'sec': round(time.time() - t0)}
            print(json.dumps(rec), flush=True); log.write(json.dumps(rec) + '\n'); log.flush()
            json.dump({'rel_rotations': [M.tolist() for M in Ms], 'start_conf': sys.argv[1]}, open(OUT + '_atlas.json', 'w'))
            if len(Ms) >= MMAX or worst[2] is None: break
            P, r = load_conf(worst[0]); U = kkm_block.frame(P, 'al'); W = np.vstack([P, np.array(worst[2])])
            v, Vnew, _ = best_fan(W, rng); Ms.append(np.linalg.pinv(U) @ Vnew)
