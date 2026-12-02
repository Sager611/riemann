import sys, numpy as np
sys.path.insert(0, 'Borsuk/agents/dr5')
from cover_check2 import *
from fractions import Fraction as Fr
lb = [Fr(0)] * 10 + [Fr(3,8)] + [Fr(1,8)]*5; ub = [Fr(92,100)] * 10 + [Fr(759,2000)] + [Fr(1,4)]*5
X = ExactRelax(lb, ub); A, b, Aeq, beq, bnds = X.floats()
print(A.shape, np.shape(b), Aeq.shape, beq.shape, len(bnds))
print(type(b), b[:3])

