"""Best power weights per configuration (agent dr5; numerical).  Uses bin/celldiam as a persistent subprocess.
Usage: bestw.py CANON.npz IDXSTART IDXEND OUT.jsonl [NSTART]"""
import sys, json, subprocess, numpy as np
from scipy.optimize import minimize
sys.path.insert(0, 'Borsuk/agents/dr5')
from dr5lib import PR
d = np.load(sys.argv[1]); C = d['C']; CL = d['CL']; R = d['r']
i0, i1, OUT = int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]; NS = int(sys.argv[5]) if len(sys.argv) > 5 else 12
p = subprocess.Popen(['Borsuk/agents/dr5/bin/celldiam'], stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True, bufsize=1)
p.stdin.write('1000000000 0 %d\n' % NS)
def ev(s, W):
    p.stdin.write(' '.join('%.12f' % v for v in s) + ' ' + ' '.join('%.12f' % v for v in W) + '\n'); p.stdin.flush()
    out = p.stdout.readline().split(); return np.array([float(v) for v in out])
def Dvec(s):
    D = np.zeros(5)
    for k, (a, b) in enumerate(PR): D[a] += s[k]; D[b] += s[k]
    return D
with open(OUT, 'a') as f:
    for i in range(i0, min(i1, len(C))):
        s = C[i]; W25 = 0.25 * Dvec(s); W25 -= W25[0]
        f25 = ev(s, W25)
        obj = lambda w4: ev(s, np.r_[0.0, w4])[0]
        x0 = W25[1:].copy(); x0[2:] += 0.04
        best = (obj(x0), x0)
        res = minimize(obj, x0, method='Nelder-Mead', options={'maxfev': 160, 'xatol': 1e-5, 'fatol': 1e-6, 'initial_simplex': x0 + 0.02 * np.r_[np.zeros((1, 4)), np.eye(4)]})
        if res.fun < best[0]: best = (res.fun, res.x)
        Wb = np.r_[0.0, best[1]]; fb = ev(s, Wb)
        f.write(json.dumps({'i': i, 'r': float(R[i]), 's': s.round(6).tolist(), 'lam': CL[i].round(5).tolist(), 'f25': f25.round(5).tolist(), 'fbest': fb.round(5).tolist(), 'Wbest': Wb.round(5).tolist()}) + '\n'); f.flush()
p.stdin.close(); p.wait()

