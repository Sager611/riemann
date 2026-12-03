"""e4_smt.py (agent t4dep, Open5 scope): attempt an EXACT refutation of ALL shifted-landscape rules at one configuration (E4).
Rule class (Lemma KKM', o5/OPEN5.md): contact-determined landscape g = (g_0..g_4) (any values on the points used), shift beta_K per K, colour
argmax_k g_k(x) + beta_k.  Pool U = exact rational points of Omega5 (strictly inside the ball) + the 5 exact contacts.  Family F of witness
sets W (subsets of U containing the contacts, pairwise distances <= 1: admissible).  Learner = z3 SMT over (g on U, beta_W, colours of
W's points): every W properly coloured (no pair at distance >= T in one class), strict argmax margin 1 (g is free, so any strict margin
scales to 1).  UNSAT => every landscape fails on some W in F at level T (with any tie-breaking: strict model is a relaxation of the rule
with closed classes... see OPEN5.md; here we refute STRICT colourings, which every working rule can be perturbed to on a finite pool).
Adversary: for the learner's g, sample shifts beta; classes of all pool points; find 5 compatible far pairs, one inside each class
(pysat colourful-clique), i.e. a KKM' witness for g; add it to F.  Loop.
Usage: e4_smt.py CONF.json T_NUM T_DEN NPOOL SEED ROUNDS OUT_PREFIX"""
import sys, os, json, time, itertools
import numpy as np
from fractions import Fraction as Fr
import z3
from pysat.solvers import Cadical153
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import blockers
J = json.load(open(sys.argv[1])); Tn, Td = int(sys.argv[2]), int(sys.argv[3]); T2 = Fr(Tn * Tn, Td * Td)
NP = int(sys.argv[4]); seed = int(sys.argv[5]); ROUNDS = int(sys.argv[6]); OUT = sys.argv[7]
rng = np.random.default_rng(seed)
C = [[Fr(t) for t in p] for p in (J.get('contacts') or J.get('contacts5'))]; R2 = Fr(J['R']); dim = len(C[0])
Cf = blockers._fl(C, dim); Rf = float(R2) ** 0.5
# exact pool: rational points on a 2^-24 grid (in the contacts' coordinates: 4D, or H in Q^5 via the basis lift)
if dim == 5: raise SystemExit('use a 4D configuration file')
pts = []
while len(pts) < NP:
    z = rng.normal(size=4); z *= Rf * rng.uniform(float(os.environ.get('E4_RMIN', '0.80')), 0.995) / np.linalg.norm(z)
    q = [Fr(int(round(v * 2 ** 24)), 2 ** 24) for v in z]
    if sum(v * v for v in q) >= R2: continue
    if all(sum((a - b) ** 2 for a, b in zip(q, p)) <= 1 for p in C): pts.append(q)
U = C + pts; n = len(U); Uf = np.array([[float(v) for v in p] for p in U])
D2 = [[None] * n for _ in range(n)]
far = np.zeros((n, n), bool); comp = np.ones((n, n), bool)
for i in range(n):
    for j in range(i + 1, n):
        d = sum((a - b) ** 2 for a, b in zip(U[i], U[j])); far[i, j] = far[j, i] = d >= T2; comp[i, j] = comp[j, i] = d <= 1
print('pool', n, 'far pairs', int(far.sum() // 2), 'incompatible pairs', int((~comp).sum() // 2), flush=True)
FP = [(i, j) for i in range(n) for j in range(i + 1, n) if far[i, j] and comp[i, j]]


def adversary(G, used, ntry=1500):
    """find beta and 5 compatible far pairs, pair k inside class k (strict argmax), all 10 points compatible; prefer reused points
    (at most KNEW points outside 'used' (+ contacts), KNEW = 0, 2, 4, ... 10)."""
    for knew in ((0, 1, 2, 3, 4, 6, 10) if len(used) >= 10 else (10,)):
        W, b = adversary_k(G, used, knew, ntry if knew < 10 else 3 * ntry)
        if W is not None: return W, b, knew
    return None, None, None


def adversary_k(G, used, knew, ntry):
    from pysat.card import CardEnc
    for t in range(ntry):
        b = rng.normal(scale=rng.choice([0.3, 1.0, 3.0]) * (np.std(G) + 1e-9), size=5)
        S = G + b; cl = np.argmax(S, 1); srt = np.sort(S, 1); strict = srt[:, -1] - srt[:, -2] > 1e-7
        byc = [[p for p in FP if cl[p[0]] == k and cl[p[1]] == k and strict[p[0]] and strict[p[1]]] for k in range(5)]
        if knew < 10: byc = [[p for p in x if sum(1 for q in p if q not in used and q >= 5) <= knew] for x in byc]
        if any(len(x) == 0 for x in byc): continue
        s = Cadical153(); var = {}; c = 0
        for k in range(5):
            for p in byc[k]: c += 1; var[(k, p)] = c
            s.add_clause([var[(k, p)] for p in byc[k]])
        keys = list(var.keys())
        for a in range(len(keys)):
            k1, p1 = keys[a]
            for b2 in range(a + 1, len(keys)):
                k2, p2 = keys[b2]
                if k1 == k2: s.add_clause([-var[keys[a]], -var[keys[b2]]]); continue
                if not all(comp[x, y] for x in p1 for y in p2): s.add_clause([-var[keys[a]], -var[keys[b2]]])
        if knew < 10:   # at most knew new points in total: new-point indicator variables
            newpts = sorted(set(q for kk in keys for q in kk[1] if q >= 5 and q not in used))
            if newpts:
                nv = {q: c + 1 + i for i, q in enumerate(newpts)}; top = c + len(newpts)
                for kk in keys:
                    for q in kk[1]:
                        if q in nv: s.add_clause([-var[kk], nv[q]])
                enc = CardEnc.atmost(lits=[nv[q] for q in newpts], bound=knew, top_id=top)
                for cl in enc.clauses: s.add_clause(cl)
        if s.solve():
            m = set(v for v in s.get_model() if v > 0); W = sorted(set(x for kk in keys if var[kk] in m for x in kk[1]))
            s.delete(); return W, b
        s.delete()
    return None, None


SOL = z3.Solver(); GV = [[z3.Real('g_%d_%d' % (u, k)) for k in range(5)] for u in range(n)]; ADDED = [0]


def learner(fam):
    """incremental: the persistent solver SOL already holds the constraints of fam[:ADDED[0]]"""
    sol = SOL; g = GV
    for w in range(ADDED[0], len(fam)):
        W = fam[w]
        Wc = list(range(5)) + [u for u in W if u >= 5]; bt = [z3.Real('b_%d_%d' % (w, k)) for k in range(5)]
        col = {u: z3.Int('c_%d_%d' % (w, u)) for u in Wc}
        for u in Wc:
            sol.add(col[u] >= 0, col[u] <= 4)
            for k in range(5):
                sol.add(z3.Implies(col[u] == k, z3.And([g[u][k] + bt[k] >= g[u][l] + bt[l] + 1 for l in range(5) if l != k])))
        for a, bb in itertools.combinations(Wc, 2):
            if far[a, bb]: sol.add(col[a] != col[bb])
    ADDED[0] = len(fam)
    r = sol.check()
    if r == z3.unsat: return None
    if r != z3.sat: return 'unknown'
    m = sol.model(); used = set(u for W in fam for u in W) | set(range(5))
    def val(x):
        v = m.eval(x, model_completion=True); return float(v.numerator_as_long()) / float(v.denominator_as_long()) if z3.is_rational_value(v) else float(v.as_decimal(12).rstrip('?'))
    G = np.array([[val(g[u][k]) for k in range(5)] for u in range(n)])
    sc = np.std(G[sorted(used)]) + 1.0
    for u in range(n):
        if u not in used: G[u] = rng.normal(scale=sc, size=5)     # unconstrained points: generic values (the learner may change them later)
    return G


fam = []; log = open(OUT + '.jsonl', 'a'); t0 = time.time()
def dump(tag): json.dump({'conf': sys.argv[1], 'T': [Tn, Td], 'pool': [[str(v) for v in p] for p in U], 'family': fam}, open(OUT + tag, 'w'))
G = rng.normal(size=(n, 5))
for rd in range(ROUNDS):
    used = set(u for Wx in fam for u in Wx)
    W, b, knew = adversary(G, used)
    if W is None:
        rec = {'round': rd, 'note': 'adversary found no witness for the current landscape on the pool (pool too sparse?)', 'fam': len(fam)}
        print(json.dumps(rec), flush=True); log.write(json.dumps(rec) + '\n'); break
    fam.append(W)
    G2 = learner(fam)
    rec = {'round': rd, 'fam': len(fam), 'witness_pts': len(W), 'new_pts': knew, 'used': len(used | set(W)), 'sec': round(time.time() - t0)}
    if G2 is None:
        rec['note'] = 'UNSAT: no landscape splits every witness set'; print(json.dumps(rec), flush=True); log.write(json.dumps(rec) + '\n')
        json.dump({'conf': sys.argv[1], 'T': [Tn, Td], 'pool': [[str(v) for v in p] for p in U], 'family': fam}, open(OUT + '_unsat.json', 'w'))
        break
    if isinstance(G2, str): rec['note'] = 'z3 unknown'; print(json.dumps(rec)); break
    G = G2; print(json.dumps(rec), flush=True); log.write(json.dumps(rec) + '\n'); log.flush()
json.dump({'conf': sys.argv[1], 'T': [Tn, Td], 'pool': [[str(v) for v in p] for p in U], 'family': fam}, open(OUT + '_fam.json', 'w'))
