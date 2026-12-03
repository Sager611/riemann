"""mkpool_um.py (agent sep4): pool = non-contact points of crux3's exact um_crux4_0900 (886-point Open4 obstruction at r = 1/3) + B95."""
import os, sys, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sep4lib as S
B = next(b for b in S.load_open4() if b['name'] == 'cert/um_crux4_0900')
X = B['Xf'][4:]
P = np.load(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'pools', 'b95.npy'))[:, :4]
np.save(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'pools', 'um0900_b95.npy'), np.vstack([X, P]))
print(len(X), len(P))
