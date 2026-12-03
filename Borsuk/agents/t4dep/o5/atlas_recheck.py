"""atlas_recheck.py (agent t4dep): re-attack a FIXED atlas (frames json, first M frames) at its configuration with many adversary
starts (open5's kkm_atlas.run) -> tau (numerical lower bound of the atlas threshold); calibrates atlas_cegar's 8-start values.
Usage: atlas_recheck.py CONF.json FRAMES.json M NSTART SEED"""
import sys, os, json, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, 'ext')); sys.path.insert(0, HERE)
import kkm_atlas
from atlas_cegar import load_conf
P, r = load_conf(sys.argv[1]); F = json.load(open(sys.argv[2])); M = int(sys.argv[3]); NST = int(sys.argv[4]); seed = int(sys.argv[5])
Vs = [np.array(V) for V in F['frames'][:M]]; t0 = time.time(); best = -1
for k in range(NST // 4):
    tau = kkm_atlas.run(P, r, Vs, np.random.default_rng(seed * 1000 + k), 4, gamma=1e-4, maxiter=300)[0]; best = max(best, tau)
    print(json.dumps({'conf': os.path.basename(sys.argv[1]), 'm': M, 'batch': k, 'tau_batch': round(tau, 6), 'tau_best': round(best, 6), 'sec': round(time.time() - t0)}), flush=True)
