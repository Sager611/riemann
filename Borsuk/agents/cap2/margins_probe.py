import sys, numpy as np
sys.path.insert(0, "Borsuk/agents/cap2")
from hopf_cert import witness, VF, lmul_float
rng = np.random.default_rng(3)
for r in [0.31, 0.315, 0.32]:
    cth = 1 - 1/(2*r); sth = np.sqrt(r - 0.25)/r
    m0 = []; mmax = []
    for _ in range(400):
        io = rng.normal(size=3); io /= np.linalg.norm(io)
        ts = []
        for k in range(5):
            L = lmul_float(io); M2 = cth*np.eye(4) + sth*L
            rows = []
            for j in range(5):
                if j == k: continue
                d = VF[k]-VF[j]; d = d/np.linalg.norm(d); rows.append(d); rows.append(d @ M2)
            A = np.array(rows)
            from scipy.optimize import linprog
            res = linprog(np.array([0,0,0,0,-1.0]), A_ub=np.hstack([-A, np.ones((8,1))]), b_ub=np.zeros(8), bounds=[(-1,1)]*4+[(None,1)], method="highs")
            ts.append(-res.fun)
        m0.append(ts[0]); mmax.append(max(ts))
    m0 = np.array(m0); mmax = np.array(mmax)
    pos = m0[m0 > 1e-9]
    print(f"r={r}: frac(cell0 captured)={np.mean(m0>1e-9):.3f}, margin quantiles (captured) 10/50/90% = {np.quantile(pos,[.1,.5,.9]).round(4) if len(pos) else None}; blocking: min over iota of max_k margin = {mmax.min():.4f}, 1% quantile {np.quantile(mmax,0.01):.4f}")
