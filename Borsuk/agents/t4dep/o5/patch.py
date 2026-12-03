"""patch.py (agent t4dep): test the 1-PATCH EXTENSION property for SEP-1: for a set K and a point x, take SEP-1 colourings c of K - x
(SAT with random phases, several per x) and check whether x can be added by recolouring ONLY its near-diametral neighbours N(x) (all other
colours frozen: they act as boundary lists for the patch N(x) ∪ {x}).  If this always succeeds, Lemma SEP follows by induction on |K|
from a LOCAL patch lemma.  Reports failures.  Usage: patch.py T NCOL FILE.npy|NAME [...]"""
import sys, os, json
import numpy as np
from pysat.solvers import Cadical153
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
T, NC = float(sys.argv[1]), int(sys.argv[2]); rng = np.random.default_rng(1)


def lists(X):
    D = np.sqrt(((X[:, None] - X[None]) ** 2).sum(2)); far = D >= T - 1e-9; np.fill_diagonal(far, False)
    return far, [[x] if x < 5 else [a for a in range(5) if not far[x, a]] for x in range(len(X))]


def colour(vs, far, L, fixed, phase_seed=None):
    vs = list(vs); idx = {v: i for i, v in enumerate(vs)}; s = Cadical153(); var = lambda v, c: 5 * idx[v] + c + 1
    for v in vs:
        allowed = [c for c in L[v] if all(not (far[v, u] and fixed[u] == c) for u in fixed)]
        if not allowed: s.delete(); return None
        s.add_clause([var(v, c) for c in allowed])
        for c in range(5):
            if c not in allowed: s.add_clause([-var(v, c)])
    for i, a in enumerate(vs):
        for b in vs[i + 1:]:
            if far[a, b]:
                for c in range(5): s.add_clause([-var(a, c), -var(b, c)])
    if phase_seed is not None:
        pr = np.random.default_rng(phase_seed); s.set_phases([int(var(v, c)) * (1 if pr.random() < 0.3 else -1) for v in vs for c in range(5)])
    if not s.solve(): s.delete(); return None
    m = set(l for l in s.get_model() if l > 0); s.delete(); return {v: next(c for c in range(5) if var(v, c) in m) for v in vs}


def kempe(x, c, far, L, n):
    """try a single Kempe swap (alpha <-> beta) freeing a colour alpha in L(x); contacts (0..4) are anchored (cannot swap)"""
    Nx = [int(u) for u in np.nonzero(far[x])[0]]
    for al in L[x]:
        for be in range(5):
            if be == al: continue
            # components of the alpha/beta subgraph containing x's alpha-coloured neighbours
            start = [u for u in Nx if c.get(u) == al]
            seen = set(start); st = list(start); ok = True
            while st:
                u = st.pop()
                if u < 5 or al not in L[u] or be not in L[u]: ok = False; break
                for w in np.nonzero(far[u])[0]:
                    w = int(w)
                    if w != x and w not in seen and c.get(w) in (al, be): seen.add(w); st.append(w)
            if not ok: continue
            if any(c.get(u) == be and u in seen for u in Nx) or any(c.get(u) == be for u in Nx if u not in seen):
                continue       # after the swap some neighbour of x would carry alpha
            return True
    return False


for arg in sys.argv[3:]:
    if arg.endswith('.npy'): X = np.load(arg)[:, :4]; name = os.path.basename(arg)
    else:
        import blockers; B = next(b for b in blockers.load_all() if b['name'] == arg); X = B['Xf']; name = arg
    far, L = lists(X); n = len(X); tests = fails = 0; free_direct = 0; kempe_ok = blocked = 0
    for x in range(5, n):
        rest = [v for v in range(5, n) if v != x]
        for k in range(NC):
            c = colour(rest, far, L, {a: a for a in range(5)}, phase_seed=1000 * x + k)
            if c is None: continue
            c.update({a: a for a in range(5)}); tests += 1
            used = set(c[u] for u in np.nonzero(far[x])[0])
            if any(a not in used for a in L[x]): free_direct += 1; continue
            Nx = [int(u) for u in np.nonzero(far[x])[0] if u >= 5]
            fixed = {u: c[u] for u in range(n) if u != x and u not in Nx}
            kok = kempe(x, c, far, L, n); kempe_ok = kempe_ok + 1 if kok else kempe_ok; blocked += 1
            if colour([x] + Nx, far, L, fixed) is None:
                fails += 1
                N2 = sorted(set(Nx) | set(int(w) for u in Nx for w in np.nonzero(far[u])[0] if w >= 5 and w != x))
                fixed2 = {u: c[u] for u in range(n) if u != x and u not in N2}
                ok2 = colour([x] + N2, far, L, fixed2) is not None
                print(json.dumps({'set': name, 'x': x, 'L(x)': L[x], '|N(x)|': len(Nx), '|N2(x)|': len(N2), 'radius2_repair': ok2, 'n_rest': n - 1}), flush=True)
    print(json.dumps({'set': name, 'n': n, 'T': T, 'tests': tests, 'x_had_free_colour': free_direct, 'blocked': blocked, 'single_kempe_swap_ok': kempe_ok,
                      'patch_repair_failures': fails}), flush=True)
