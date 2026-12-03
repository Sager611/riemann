"""petfit.py — mechanism test (numerical): for a configuration P (R^4, basis BH) and rotations Q, does one of the 27 Petersen blocking
structures (open5 Lemma PB) of the frame Q U, placed at the critical radius sqrt(3/10), fit strictly inside Omega5 (|z - p_u| < 1 for all
contacts)? Condition per structure point m: <Q m, p_u> > kappa(R) = (0.3 + R - 1)/(2 sqrt 0.3). Usage: petfit.py CONF.json NROT SEED"""
import sys, json, itertools, numpy as np
sys.path.insert(0, __import__('os').path.dirname(__file__))
from joint import U
V2 = list(itertools.combinations(range(5), 2)); idx = {v: i for i, v in enumerate(V2)}
adj = lambda a, b: not set(a) & set(b)
structs = []
for choice in itertools.product(range(3), repeat=5):
    chords = []
    for s in range(5):
        a, b, c, d = [t for t in range(5) if t != s]
        mt = [((a, b), (c, d)), ((a, c), (b, d)), ((a, d), (b, c))][choice[s]]
        chords.append(frozenset(mt))
    E = set(v for ch in chords for v in ch)
    edges = set(frozenset((x, y)) for x in E for y in E if x < y and adj(x, y))
    if edges == set(chords): structs.append(sorted(idx[v] for v in E))
structs = [list(x) for x in sorted(set(map(tuple, structs)))]
M = np.array([-(U[x] + U[y]) / np.linalg.norm(U[x] + U[y]) for x, y in V2])      # 10 critical directions (rows)
def haar(rng):
    A = rng.normal(size=(4, 4)); Q, Rr = np.linalg.qr(A); return Q * np.sign(np.diag(Rr))
if __name__ == '__main__':
    C = json.load(open(sys.argv[1])); P = np.array(C['P']); R = C['r']; n, seed = int(sys.argv[2]), int(sys.argv[3])
    kappa = (0.3 + R - 1) / (2 * np.sqrt(0.3)); rng = np.random.default_rng(seed)
    print('structures:', len(structs), 'sizes', sorted(set(len(s) for s in structs)), 'kappa', round(kappa, 4))
    def fits(Q):
        G = (M @ Q.T) @ P.T - kappa                 # 10 x 5 margins
        mv = G.min(1)                               # per critical point: min over contacts
        return max(mv[s].min() for s in structs)    # best structure's worst margin
    vals = np.array([fits(haar(rng)) for _ in range(n)])
    print('aligned (Q = I): best structure margin %.4f' % fits(np.eye(4)))
    print('Haar: fraction with a strictly fitting structure %.4f; margin quantiles min %.4f 1%% %.4f 50%% %.4f' % ((vals > 0).mean(), vals.min(), np.quantile(vals, 0.01), np.median(vals)))

