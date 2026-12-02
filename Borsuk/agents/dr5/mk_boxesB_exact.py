import sys, pickle, os
os.environ['DR5_BAND'] = 'B'
sys.path.insert(0, 'Borsuk/agents/dr5')
from fractions import Fraction as Fr
import cover_check
print(cover_check.LMIN)
B = cover_check.boxes_exact(Fr(1, 128)); pickle.dump(B, open('Borsuk/agents/dr5/out/boxes_exact_128_B.pkl', 'wb')); print(len(B))

