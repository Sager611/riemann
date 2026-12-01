#!/usr/bin/env python3
"""Branch and bound for 'is there a compatible S (all pairwise squared distances <= s) whose s-graph is not
K-colourable', node D10.  Searches a (K+1)-critical H inside S with forced vertices F (e.g. a lens edge x0, y).
Node (I, C): I = vertices of H decided in, C = candidates (compatible with all of I).  Reductions: drop candidates with
fewer than K neighbours in G[I u C] (a (K+1)-critical H has minimum degree >= K); fail if a vertex of I has fewer.
Bound: a K-colouring of G[I u C] (tabu) closes the node (every candidate H is an induced subgraph).  Leaf: I u C pairwise
compatible and tabu fails -> kissat; UNSAT = FOUND (S = I u C).  Branch on the candidate with most incompatibilities.
Usage: bnb_colour.py FILE.npy s K F1,F2,... TL OUT TAG"""
import sys, json, os, time, subprocess, tempfile, numpy as np
sys.path.insert(0, 'Borsuk/code')
from tabu import colour_tabu
fn, s, K, Fs, TL, out, tag = sys.argv[1], float(sys.argv[2]), int(sys.argv[3]), sys.argv[4], float(sys.argv[5]), sys.argv[6], sys.argv[7]
V = np.load(fn).astype(float); n = len(V); nr = (V * V).sum(1); t0 = time.time()
D = nr[:, None] + nr[None, :] - 2 * V @ V.T
E = np.abs(D - s) < 1e-7; np.fill_diagonal(E, False)          # diametral edges
INC = D > s + 1e-7                                              # incompatible pairs
F = [int(x) for x in Fs.split(',')] if Fs else []
stats = {'nodes': 0, 'col': 0, 'leaf': 0, 'maxdepth': 0}
KTL = float(os.environ.get('BNB_KTL', '0'))   # kissat fallback (seconds) when tabu fails; 0 = off
def colourable(idx):
    sub = E[np.ix_(idx, idx)]; U, W = np.nonzero(np.triu(sub, 1))
    if len(U) == 0: return True
    for sd in (1, 2):
        c, conf = colour_tabu(len(idx), U.astype(np.int32), W.astype(np.int32), k=K, iters=60000 * sd, seed=sd)
        if conf == 0:
            assert not np.any(c[U] == c[W]), 'tabu colouring not proper'
            return True
    if KTL > 0:
        m = len(idx); fd, f2 = tempfile.mkstemp(suffix='.cnf'); os.close(fd)
        with open(f2, 'w') as f:
            f.write('p cnf %d %d\n' % (m * K, m + len(U) * K))
            for v in range(m): f.write(' '.join(str(v * K + q + 1) for q in range(K)) + ' 0\n')
            for a, b in zip(U.tolist(), W.tolist()):
                for q in range(K): f.write('-%d -%d 0\n' % (a * K + q + 1, b * K + q + 1))
        r = subprocess.run(['bash', '.scratch/memcap.sh', '200', str(int(KTL)), 'Borsuk/.scratch/tools/kissat/build/kissat', '-q', f2], capture_output=True, text=True); os.remove(f2)
        if r.returncode == 10:
            col = np.full(m, -1)
            for L in (int(x) for l in r.stdout.split('\n') if l.startswith('v') for x in l.split()[1:]):
                if L > 0: col[(L - 1) // K] = (L - 1) % K
            assert (col >= 0).all() and not np.any(col[U] == col[W]); stats['kis'] = stats.get('kis', 0) + 1
            return True
    return False
def kissat_unsat(idx):
    sub = E[np.ix_(idx, idx)]; U, W = np.nonzero(np.triu(sub, 1)); m = len(idx)
    fd, f2 = tempfile.mkstemp(suffix='.cnf'); os.close(fd)
    with open(f2, 'w') as f:
        f.write('p cnf %d %d\n' % (m * K, m + len(U) * K))
        for v in range(m): f.write(' '.join(str(v * K + c + 1) for c in range(K)) + ' 0\n')
        for a, b in zip(U.tolist(), W.tolist()):
            for c in range(K): f.write('-%d -%d 0\n' % (a * K + c + 1, b * K + c + 1))
    rc = subprocess.run(['Borsuk/.scratch/tools/kissat/build/kissat', '-q', f2], capture_output=True).returncode
    os.remove(f2); return rc == 20
found = None
def node(I, C, depth):
    global found
    stats['nodes'] += 1; stats['maxdepth'] = max(stats['maxdepth'], depth)
    if time.time() - t0 > TL: raise TimeoutError
    I = list(I); C = set(C)
    while True:   # min-degree reduction
        A = np.array(sorted(set(I) | C)); deg = E[np.ix_(A, A)].sum(1); dd = dict(zip(A.tolist(), deg.tolist()))
        if any(dd[v] < K for v in I): return
        drop = {v for v in C if dd[v] < K}
        if not drop: break
        C -= drop
    A = np.array(sorted(set(I) | C))
    if colourable(A): stats['col'] += 1; return
    Cl = sorted(C); 
    inc = INC[np.ix_(Cl, Cl)].sum(1) if Cl else np.zeros(0)
    if len(Cl) == 0 or inc.max() == 0:
        stats['leaf'] += 1
        if kissat_unsat(A): found = A.tolist(); raise StopIteration
        return
    v = Cl[int(np.argmax(inc))]
    node(I + [v], {u for u in C if u != v and not INC[v, u]}, depth + 1)
    node(I, C - {v}, depth + 1)
C0 = {u for u in range(n) if u not in F and not any(INC[f, u] for f in F)}
res = 'NONE'
try: node(F, C0, 0)
except TimeoutError: res = 'TIME'
except StopIteration: res = 'FOUND'
rec = {'tag': tag, 'n': n, 's': s, 'K': K, 'forced': F, 'result': res, 'sec': round(time.time() - t0, 1)} | stats
if found: rec['S'] = found
with open(out, 'a') as f: f.write(json.dumps(rec) + '\n')
print(json.dumps(rec))
