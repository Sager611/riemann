"""ruleopt_b.py (agent t4dep): NUMERICAL contact-frame PD rule, shared c and beta, per-vertex offsets b, over a configuration simplex.
Usage: ruleopt_b.py INPUT.in (t4pd input whose vertices and sites start the optimisation) ITERS OUT.in"""
import sys, json, time, numpy as np
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from pdcf import *
toks = open(sys.argv[1]).read().split(); pos = 4
def nxt():
    global pos; pos += 1; return toks[pos - 1]
def hx(t): return float.fromhex(t) if t.startswith(('0x', '-0x')) else float(t)
NV = int(nxt()); svs = [np.array([hx(nxt()) for _ in range(6)]) for _ in range(NV)]
mode = nxt(); K = int(nxt()); Sc = np.zeros((K, 3)); col = []; Bv = np.zeros((NV, K, 2))
for k in range(K):
    Sc[k] = [hx(nxt()) for _ in range(3)]
    if mode == 'sites': bb = [hx(nxt()), hx(nxt())]; Bv[:, k] = bb
    col.append(int(nxt()))
if mode == 'sitesv':
    for v in range(NV):
        for k in range(K): Bv[v, k] = [hx(nxt()), hx(nxt())]
cfgs = make_cfgs(svs); IT = int(sys.argv[2])
Sc4 = np.c_[Sc, Bv[:, :, 0].mean(0)]; Bo = Bv[:, :, 1].copy()
v0, vals0, _ = evaluate_multi_b(Sc4, Bo, col, cfgs, starts(48, 3)); print('init', round(v0, 6), np.round(vals0, 5).tolist(), flush=True)
t0 = time.time(); Sc4, Bo, val, vals = slp_multi_b(Sc4, Bo, col, cfgs, IT, log=True)
Sc4, Bo = normalize_b(Sc4, Bo); Sc4 = dyadic(Sc4); Bo = dyadic(Bo)
v3, vals3, _ = evaluate_multi_b(Sc4, Bo, col, cfgs, starts(48, 3)); print('final rounded', round(v3, 6), np.round(vals3, 5).tolist(), round(time.time() - t0, 1), flush=True)
write_t4pd_b(sys.argv[3], svs, Sc4, Bo, col)
