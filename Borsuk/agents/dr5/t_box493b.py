import sys, pickle, math, numpy as np
sys.path.insert(0, 'Borsuk/agents/dr5')
from fractions import Fraction as Fr
from scipy.optimize import linprog
import cover_check2 as cc
from cover_check2 import ExactRelax, NV, PR, H2, SMAX, R0, R1
boxes = pickle.load(open('Borsuk/agents/dr5/out/boxes_exact_128.pkl', 'rb')); blo, bhi = boxes[493]
T0, T1 = Fr('0.5'), Fr('0.54')
lb = [Fr(0)] * 10 + [R0] + list(blo); ub = [SMAX] * 10 + [R1] + list(bhi); lb[0] = max(lb[0], T0); ub[0] = min(ub[0], T1)
for k, (a, b) in enumerate(PR): ub[k] = min(ub[k], max(Fr(0), 1 - H2 / min(ub[11 + a], ub[11 + b]) ** 2))
X = ExactRelax(lb, ub)
orig_solve = X.solve
def solve(c, maxit=25):
    for it in range(maxit):
        res = X.lp(c)
        if res.status != 0:
            print('  it', it, 'status', res.status, res.message, 'ncuts', len(X.cut_exact))
            if res.status == 2:
                e = X.empty_proof(); print('  empty_proof ->', e)
                A, b, Aeq, beq, bnds = X.floats()
                A1 = np.vstack([np.c_[A, -np.ones(len(A))], np.c_[Aeq, -np.ones(6)], np.c_[-Aeq, -np.ones(6)]]); b1 = np.r_[b, beq, -beq]
                r1 = linprog(np.r_[np.zeros(NV), 1.0], A_ub=A1, b_ub=b1, bounds=bnds + [(0, 10)], method='highs'); print('  phase1 status', r1.status, r1.message, r1.fun if r1.status == 0 else None)
            return ('fail', None)
        if X.gen_cuts(res.x) == 0 or it == maxit - 1: return 'val', X.safe_bound(c, res)
    return 'fail', None
for k in range(16):
    for sgn in (1, -1):
        c = [0] * NV; c[k] = sgn; st, val = solve(c)
        print('k', k, 'sgn', sgn, st, float(val) if val is not None else None)
        if st != 'val': sys.exit()
        if sgn == 1: X.ub[k] = min(X.ub[k], Fr(math.ceil(val * 2**30), 2**30))
        else: X.lb[k] = max(X.lb[k], Fr(math.floor(-val * 2**30), 2**30))

