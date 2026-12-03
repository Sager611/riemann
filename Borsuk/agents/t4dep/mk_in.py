import sys, numpy as np
sys.path.insert(0, 'Borsuk/agents/t4dep')
from pdcf import *
A = np.load(sys.argv[1]); S, col = A[:, :5], [int(v) for v in A[:, 5]]
import json; svs = json.load(open(sys.argv[2]))['svs']
write_t4pd(sys.argv[3], svs, S, col)
