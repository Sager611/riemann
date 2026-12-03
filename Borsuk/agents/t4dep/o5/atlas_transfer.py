"""atlas_transfer.py (agent t4dep, Open5 scope): TRANSFER of a finite fan atlas between five-contact configurations.
The atlas learned at a source configuration (atlas_cegar.py frames) is written relative to the source's Procrustes-aligned frame
U(P) (open5's 'al'): V_j = U(P) M_j with M_j orthogonal; at a target configuration P' the atlas is {U(P') M_j} (a contact-determined
rule: frames from the contacts, apex per K).  For each target: joint KKM adversary (open5's kkm_atlas.run, NSTART starts) -> tau
(NUMERICAL lower bound of the atlas threshold there).  DECISION (named before running): tau <= 0.98 at every target => one relative atlas
is a configuration-uniform candidate for the bulk; tau >= 0.99 at most targets => atlases are configuration-local.
Usage: atlas_transfer.py SRC_CONF.json SRC_FRAMES.json M NSTART SEED TARGET_CONF.json [...]"""
import sys, os, json, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, 'ext')); sys.path.insert(0, HERE)
import kkm_atlas, kkm_block
from atlas_cegar import load_conf

Ps, rs = load_conf(sys.argv[1]); F = json.load(open(sys.argv[2])); M = int(sys.argv[3]); NST = int(sys.argv[4]); seed = int(sys.argv[5])
Ual = kkm_block.frame(Ps, 'al'); Ms = []
for V in F['frames'][:M]:
    Mj = np.linalg.pinv(Ual) @ np.array(V); err = np.abs(Mj @ Mj.T - np.eye(4)).max(); Ms.append(Mj)
    assert err < 1e-6, ('not orthogonal', err)
rng = np.random.default_rng(seed)
for tgt in sys.argv[6:]:
    P, r = load_conf(tgt); U2 = kkm_block.frame(P, 'al'); Vs = [U2 @ Mj for Mj in Ms]; t0 = time.time()
    tau, B, X = kkm_atlas.run(P, r, Vs, rng, NST, gamma=1e-4, maxiter=300)
    tau1 = kkm_atlas.run(P, r, Vs[:1], rng, 4, gamma=1e-4, maxiter=300)[0]
    print(json.dumps({'src': os.path.basename(sys.argv[1]), 'target': os.path.basename(tgt), 'r': round(r, 6), 'm': M, 'tau': round(tau, 6),
                      'tau_aligned_alone': round(tau1, 6), 'sec': round(time.time() - t0)}), flush=True)
