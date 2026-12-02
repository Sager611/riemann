"""exact2npy.py — float array (contacts first) from an exact set JSON (exactify5.py format), for rotmeasure5.py (agent low5).
Usage: exact2npy.py SET.json OUT.npy"""
import sys, json, numpy as np
from fractions import Fraction as Fr
D = json.load(open(sys.argv[1])); P = np.array([[float(Fr(t)) for t in p] for p in D['contacts']]); Y = np.array(D['points'], float) / D['SCALE']
np.save(sys.argv[2], np.vstack([P, Y])); print(len(P) + len(Y))
