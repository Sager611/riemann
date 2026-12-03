"""kkm_certx.py — exact KKM blocking certificate with EXACT unit pairs (agent open5): y_s = x_s + u_s with u_s a rational unit vector
(inverse stereographic image of a rational point), so |x_s - y_s| = 1 exactly (T2 = 1). Needs a float solution with slack in every
other constraint (kkm_block.py with KKM_SLACK > 0). Output format as kkm_cert.py; check with kkm_verify.py.
Usage: kkm_certx.py LOW5CERT.json SOL.json OUT.json [DENOM_EXP]"""
import sys, json
from fractions import Fraction as Fr

def rat_unit(w, den):
    """rational unit vector near the float unit vector w (len 4), via inverse stereographic projection from the pole -e_k
    where k maximises |w_k| (the pole opposite the largest coordinate keeps the projection bounded)."""
    k = max(range(4), key=lambda i: abs(w[i])); sgn = 1 if w[k] > 0 else -1
    idx = [i for i in range(4) if i != k]
    a = [Fr(round(w[i] / (1 + sgn * w[k]) * den), den) for i in idx]          # projection from the pole -sgn*e_k
    q = sum(t * t for t in a); u = [Fr(0)] * 4
    for j, i in enumerate(idx): u[i] = 2 * a[j] / (1 + q)
    u[k] = sgn * (1 - q) / (1 + q)
    return u

def main():
    C = json.load(open(sys.argv[1])); S = json.load(open(sys.argv[2])); out = sys.argv[3]
    e = int(sys.argv[4]) if len(sys.argv) > 4 else 40; den = 2 ** e
    assert S['frame'] == 'pow'
    R = Fr(C['R']); P = [[Fr(t) for t in p] for p in C['contacts']]
    Xf = S['X']; X = [[Fr(round(v * den), den) for v in x] for x in Xf[:5]]
    Y = []
    for s in range(5):
        d = [Xf[s + 5][i] - Xf[s][i] for i in range(4)]; n = sum(t * t for t in d) ** 0.5; w = [t / n for t in d]
        u = rat_unit(w, den); Y.append([X[s][i] + u[i] for i in range(4)])
    b = [Fr(round(v * den), den) for v in S['b']]
    json.dump({'R': str(R), 'contacts': [[str(t) for t in p] for p in P], 'x': [[str(t) for t in x] for x in X],
               'y': [[str(t) for t in x] for x in Y], 'b': [str(t) for t in b], 'T2': '1', 'src': [sys.argv[1], sys.argv[2]],
               'tau_float': S['tau'], 'gamma_float': S['gamma'], 'note': 'exact unit pairs: y_s = x_s + rational unit vector'}, open(out, 'w'), indent=0)
    print(out)

if __name__ == '__main__':
    main()
