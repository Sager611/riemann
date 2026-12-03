"""ruleopt_v.py (agent t4dep): NUMERICAL contact-frame PD rule with per-vertex (beta, b) over a configuration simplex.
Usage: ruleopt_v.py CFG.json ITERS OUT.npz [init_sites.npy]"""
import sys, json, time, numpy as np
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from pdcf import *
cfgj = json.load(open(sys.argv[1])); svs = [np.array(s, float) for s in cfgj['svs']]; IT = int(sys.argv[2]); OUT = sys.argv[3]
cfgs = make_cfgs(svs); S0 = np.load(sys.argv[4])[:, :5] if len(sys.argv) > 4 else np.load(cfgj['init'])[:, :5]
Sc = S0[:, :3].copy(); Bv = np.repeat(S0[None, :, 3:5], len(svs), axis=0)
col = list(range(5)); t0 = time.time()
v0, vals0, _ = evaluate_multi_v(Sc, Bv, col, cfgs, starts(48, 3)); print('init', round(v0, 6), np.round(vals0, 5).tolist(), flush=True)
Sc, Bv, val, vals = slp_multi_v(Sc, Bv, col, cfgs, IT, log=True)
Sc, Bv = normalize_v(Sc, Bv); Sc = dyadic(Sc); Bv = dyadic(Bv)
v3, vals3, _ = evaluate_multi_v(Sc, Bv, col, cfgs, starts(48, 3)); print('final rounded', round(v3, 6), np.round(vals3, 5).tolist(), round(time.time() - t0, 1), flush=True)
np.savez(OUT, Sc=Sc, Bv=Bv, svs=np.array(svs), val=v3)
