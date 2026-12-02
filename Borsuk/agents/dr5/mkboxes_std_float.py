import sys, os, numpy as np
sys.path.insert(0, 'Borsuk/agents/dr5')
from covlib import sorted_boxes
from slicelib import LMIN, LMAX, BAND
B = sorted_boxes(2.0 ** -7); A = np.array([np.r_[lo, hi] for lo, hi in B])
P = 'Borsuk/agents/dr5/out/boxes_w7_%sstd.npy' % BAND; np.save(P, A); print(BAND, 'LMIN', LMIN, 'LMAX', LMAX, len(A), '->', P)
