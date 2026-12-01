#!/usr/bin/env python3
"""Random 6-critical subgraphs of a 6-chromatic graph H and their realisation penalty in R^4 (direct counterexample
search: a 6-chromatic graph with penalty 0 in R^4 would be a counterexample).  Extraction: random order of vertices,
then edges; delete whenever the rest stays non-5-colourable (SAT).  Penalty: gf2.penalty_fn, L-BFGS, STARTS starts.
Usage: crit_sub.py GRAPH TRIALS STARTS SEED [d]"""
import sys, json, numpy as np
sys.path.insert(0, 'Borsuk/agents/cex4')
from gf2 import load, penalty_fn, chi_le
from scipy.optimize import minimize
spec, TR, NS, seed = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]); d = int(sys.argv[5]) if len(sys.argv) > 5 else 4
rng = np.random.default_rng(seed); N0, E0 = load(spec)
assert not chi_le(N0, E0, 5)
def relabel(V, E):
    m = {v: i for i, v in enumerate(sorted(V))}; return len(V), [(m[a], m[b]) for a, b in E]
def critical(E):
    V = set(range(N0)); E = list(E)
    for v in rng.permutation(N0):
        E2 = [e for e in E if v not in e]; V2 = V - {int(v)}
        n, Er = relabel(V2, E2)
        if not chi_le(n, Er, 5): V, E = V2, E2
    order = rng.permutation(len(E)); keep = list(E)
    for k in order:
        e = E[k]; E2 = [f for f in keep if f != e]; n, Er = relabel(V, E2)
        if not chi_le(n, Er, 5): keep = E2
    return relabel(V, keep)
def pen(n, E):
    f, NE = penalty_fn(n, E, d); best = np.inf
    for s in range(NS):
        z0 = rng.normal(size=n * d) * rng.uniform(0.2, 0.6)
        r = minimize(f, z0, jac=True, method='L-BFGS-B', options={'maxiter': 30000, 'gtol': 1e-15, 'ftol': 1e-18})
        best = min(best, r.fun)
    return best
seen = set()
for t in range(TR):
    n, E = critical(E0)
    deg = np.bincount(np.array(E).ravel(), minlength=n)
    key = (n, len(E), tuple(sorted(deg)))
    p = pen(n, E) if key not in seen else None; seen.add(key)
    print(json.dumps({'graph': spec, 'trial': t, 'N': n, 'E': len(E), 'deg': [int(deg.min()), int(deg.max())], 'penalty_R%d' % d: p}))
    sys.stdout.flush()
