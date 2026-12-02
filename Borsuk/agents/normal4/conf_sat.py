# conf_sat.py S.npy OUTPREFIX : conflict graph (lenses, FIXED_FAMILY.md) of a point set + kissat 5-colourability
import numpy as np, sys, subprocess, os, time, json
import fixed_test as ft
S = np.load(sys.argv[1]); pref = sys.argv[2]; n = len(S)
t0 = time.time()
fn = pref + '.pts'; eo = pref + '.edges'
ft.write_pts(fn, S)
subprocess.run([ft.BIN, 'pairs', fn, eo], check=True)
E = np.fromfile(eo, sep=' ').reshape(-1, 4)
far = int((E[:,3] == 1).sum()); par = len(E) - far
Ei = E[:, :2].astype(np.int64); del E
cnf = pref + '.cnf'
with open(cnf, 'w') as f:
    f.write(f'p cnf {5*n} {n + 5*len(Ei) + 3}\n')
    for i in range(n): f.write(' '.join(str(5*i+c+1) for c in range(5)) + ' 0\n')
    for c in range(5):
        np.savetxt(f, np.c_[-(5*Ei[:,0]+c+1), -(5*Ei[:,1]+c+1), np.zeros(len(Ei), dtype=np.int64)], fmt='%d')
    for k in range(3): f.write(f'{5*k+k+1} 0\n')
KIS = os.environ.get('KISSAT', 'kissat')
res = subprocess.run([KIS, '-q', '--time=' + os.environ.get('KTL', '20000'), cnf], capture_output=True, text=True)
st = 'SAT' if res.returncode == 10 else ('UNSAT' if res.returncode == 20 else f'rc{res.returncode}')
print(json.dumps({'S': sys.argv[1], 'n': n, 'edges': len(Ei), 'far': far, 'parallel': par, 'result': st, 'sec': round(time.time()-t0, 1)}), flush=True)
