"""Exact (Fraction) re-check of a certificate file, mirror of the Lean checker (P7Chk.leafOK / leafCore).
Usage: exactcheck.py CERT R0NUM R0DEN DNUM DDEN [SAMPLE_PER_FACET]   (SAMPLE = 0: all leaves)"""
import sys
import math
import random
from fractions import Fraction as F

PR = [(0, 1), (0, 2), (0, 3), (0, 4), (1, 2), (1, 3), (1, 4), (2, 3), (2, 4), (3, 4)]
SCALE = 2 ** 24
ETA = F(1, 2 ** 24)
SQK = 30


def gram(q):
    E = [[None] * 4 for _ in range(4)]
    for j in range(4):
        for k in range(4):
            if j == k:
                E[j][k] = q[(0, j + 1)]
            else:
                a, b = sorted((j + 1, k + 1))
                E[j][k] = (q[(0, j + 1)] + q[(0, k + 1)] - q[(a, b)]) / 2
    return E


def verts(D):
    out = []
    for v in range(11):
        q = {p: F(1) for p in PR}
        if v > 0:
            q[PR[v - 1]] = 1 - D
        out.append(gram(q))
    return out


TQ = [[(F(1) if i == j else F(0)) - F(1, 7) for j in range(4)] for i in range(4)]


def succ_above(k, i):
    return i if i < k else i + 1


def sqrt_up(N):
    m = math.ceil(N * 4 ** SQK)
    if m < 0:
        m = 0
    return F(math.isqrt(m) + 1, 2 ** SQK)


def check_leaf(VQ, k, s, c, sg, m):
    nu1, th1, nu2, th2 = m
    if any(x < 0 for x in nu1 + th1 + nu2 + th2):
        return False
    Th1, Th2 = sum(th1), sum(th2)
    if Th1 <= 0 or Th2 <= 0:
        return False
    cf = [None] * 4
    for i in range(3):
        cf[succ_above(k, i)] = c[i]
    cf[k] = F(s)
    d0 = [sum(TQ[j][l] * cf[l] for l in range(4)) for j in range(4)]
    cols = [succ_above(k, i) for i in range(3)]
    rad = [sum(sg[i] * abs(TQ[j][cols[i]]) for i in range(3)) for j in range(4)]
    P1 = [0 if nu1[j] >= rad[j] else 1 for j in range(4)]
    P2 = [0 if nu2[j] >= rad[j] else 1 for j in range(4)]
    w1 = [d0[j] + nu1[j] - 2 * th1[j] for j in range(4)]
    w2 = [-d0[j] + nu2[j] - 2 * th2[j] for j in range(4)]
    for E in VQ:
        eps = [E[j][j] for j in range(4)]
        Ew1 = [sum(E[j][l] * w1[l] for l in range(4)) for j in range(4)]
        Ew2 = [sum(E[j][l] * w2[l] for l in range(4)) for j in range(4)]
        Ed0 = [sum(E[j][l] * d0[l] for l in range(4)) for j in range(4)]
        N = sum(d0[j] * Ed0[j] for j in range(4))
        n = sqrt_up(N)
        A = (sum(w1[j] * Ew1[j] for j in range(4)) / (4 * Th1) + sum(w1[j] * eps[j] for j in range(4)) / 2 + Th1
             + sum(w2[j] * Ew2[j] for j in range(4)) / (4 * Th2) + sum(w2[j] * eps[j] for j in range(4)) / 2 + Th2 - N / n)
        g = [P1[j] * (Ew1[j] / (2 * Th1) + eps[j] / 2) - P2[j] * (Ew2[j] / (2 * Th2) + eps[j] / 2) - Ed0[j] / n for j in range(4)]
        Q = [[P1[j] * E[j][l] * P1[l] / (4 * Th1) + P2[j] * E[j][l] * P2[l] / (4 * Th2) for l in range(4)] for j in range(4)]
        lin = sum(sg[i] * abs(sum(TQ[j][cols[i]] * g[j] for j in range(4))) for i in range(3))
        quad = sum(sg[i] * sg[ll] * abs(sum(TQ[j][cols[i]] * Q[j][mm] * TQ[mm][cols[ll]] for j in range(4) for mm in range(4)))
                   for i in range(3) for ll in range(3))
        if A + lin + quad > -ETA:
            return False
    return True


def leaves(toks, i, c, sg, out):
    if toks[i] == 'N':
        ax = int(toks[i + 1])
        h = sg[ax] / 2
        sg2 = tuple(h if j == ax else sg[j] for j in range(3))
        cl = tuple(c[j] - h if j == ax else c[j] for j in range(3))
        cr = tuple(c[j] + h if j == ax else c[j] for j in range(3))
        i = leaves(toks, i + 2, cl, sg2, out)
        return leaves(toks, i, cr, sg2, out)
    m = [F(int(t), SCALE) for t in toks[i + 1:i + 17]]
    out.append((c, sg, (m[0:4], m[4:8], m[8:12], m[12:16])))
    return i + 17


if __name__ == '__main__':
    lines = open(sys.argv[1]).read().splitlines()
    D = F(int(sys.argv[4]), int(sys.argv[5]))
    sample = int(sys.argv[6]) if len(sys.argv) > 6 else 0
    VQ = verts(D)
    toks = ' '.join(lines[1:]).split()
    i = 0
    random.seed(1)
    bad = 0
    total = 0
    for f in range(8):
        k, s = f // 2, (1 if f % 2 == 0 else -1)
        out = []
        i = leaves(toks, i, (F(0), F(0), F(0)), (F(1), F(1), F(1)), out)
        chosen = out if sample == 0 else random.sample(out, min(sample, len(out)))
        nb = sum(0 if check_leaf(VQ, k, s, c, sg, m) else 1 for (c, sg, m) in chosen)
        bad += nb
        total += len(chosen)
        print('facet', f, 'leaves', len(out), 'checked', len(chosen), 'bad', nb, flush=True)
    assert i == len(toks)
    print('RESULT', 'OK' if bad == 0 else 'FAIL', 'checked', total, 'bad', bad)
