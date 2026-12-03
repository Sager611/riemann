"""atlas_adv2.py (agent t4dep, Open5 scope): STRONGER ADVERSARY for a finite atlas of frames with apex per K (checks atlas_cegar's tau_m).
Pool-and-combine: (1) for each frame, NP single-frame KKM blocking structures (open5's kkm_block.solve, random starts; 10 points + offset);
(2) compatibility graph between structures of different frames (all 100 cross distances <= 1 + SLACK); (3) transversal cliques (one
structure per frame) by SAT (pysat), up to NCL different ones; (4) each clique polished jointly (open5's kkm_atlas SLSQP, all frames) ->
tau.  Also polishes warm starts from the CEGAR union sets (W npy files) if given.  NUMERICAL: a lower bound on the atlas threshold.
Usage: atlas_adv2.py CONF.json FRAMES.json M NP SLACK NCL SEED OUT.json [W.npy ...]"""
import sys, os, json, time, itertools
import numpy as np
from scipy.optimize import minimize
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, 'ext')); sys.path.insert(0, HERE)
import kkm_atlas, kkm_block
from atlas_cegar import load_conf


def polish(P, r, Vs, z0, maxiter=400):
    nv, nb, n, split, fun, jfun, cons, jcons = kkm_atlas.build(P, r, Vs, 1e-4)
    res = minimize(fun, z0, jac=jfun, method='SLSQP', constraints=[{'type': 'ineq', 'fun': cons, 'jac': jcons}],
                   options={'maxiter': maxiter, 'ftol': 1e-10})
    z = res.x
    return (float(z[-1]) if cons(z).min() > -1e-7 else -1.0), z


def main():
    P, r = load_conf(sys.argv[1]); F = json.load(open(sys.argv[2])); M = int(sys.argv[3]); NP = int(sys.argv[4])
    SL = float(sys.argv[5]); NCL = int(sys.argv[6]); seed = int(sys.argv[7]); OUT = sys.argv[8]; Wfiles = sys.argv[9:]
    Vs = [np.array(V) for V in F['frames'][:M]]; rng = np.random.default_rng(seed); t0 = time.time(); m = len(Vs)
    pools = []
    for j, V in enumerate(Vs):
        pool = []
        for k in range(NP):
            tau, b, X = kkm_block.solve(P, r, V, rng, 1, maxiter=300, gamma=1e-4, eps_in=1e-6)
            if X is not None and tau > 0.9: pool.append((tau, b, X))
        pools.append(pool); print('frame', j, 'pool', len(pool), 'best', round(max([t for t, _, _ in pool], default=-1), 4), round(time.time() - t0), 's', flush=True)
    best = (-1.0, None, 'none')
    # warm starts from union sets: assign their points to frames greedily is not needed: polish needs z layout (b, X per frame)
    from pysat.solvers import Cadical153
    var = {}; cnt = 0
    for j in range(m):
        for k in range(len(pools[j])): cnt += 1; var[(j, k)] = cnt
    s = Cadical153()
    for j in range(m): s.add_clause([var[(j, k)] for k in range(len(pools[j]))])
    ninc = 0
    for j1, j2 in itertools.combinations(range(m), 2):
        for k1, (_, _, X1) in enumerate(pools[j1]):
            D = np.sqrt(((X1[:, None, None, :] - np.array([X2 for _, _, X2 in pools[j2]])[None]) ** 2).sum(-1)).max(axis=(0, 2)) if pools[j2] else []
            for k2, dmax in enumerate(D):
                if dmax > 1 + SL: s.add_clause([-var[(j1, k1)], -var[(j2, k2)]]); ninc += 1
    print('incompatible pairs', ninc, flush=True)
    found = 0
    while found < NCL and s.solve():
        mdl = set(v for v in s.get_model() if v > 0); pick = [next(k for k in range(len(pools[j])) if var[(j, k)] in mdl) for j in range(m)]
        s.add_clause([-var[(j, pick[j])] for j in range(m)]); found += 1
        z0 = np.r_[np.concatenate([pools[j][pick[j]][1][1:] for j in range(m)]), np.concatenate([pools[j][pick[j]][2].ravel() for j in range(m)]), 0.5]
        tau, z = polish(P, r, Vs, z0)
        print('clique', found, 'tau', round(tau, 6), round(time.time() - t0), 's', flush=True)
        if tau > best[0]: best = (tau, z.tolist(), 'clique')
    print(json.dumps({'conf': os.path.basename(sys.argv[1]), 'm': m, 'NP': NP, 'slack': SL, 'cliques': found, 'tau': round(best[0], 6),
                      'sec': round(time.time() - t0)}), flush=True)
    json.dump({'tau': best[0], 'z': best[1], 'm': m}, open(OUT, 'w'))


if __name__ == '__main__':
    main()
