"""bigvals.py (agent sep4): values val_COL and val_SEP4c / val_SEP4-1 (least t at which G_t is 5-colourable / the rule colours the set)
for the large exact Open4 sets (n > 900) that sep4_admit.py skipped.  numerical (float graph; SAT exact on it).
Usage: bigvals.py OUT.jsonl LO NAME..."""
import sys, os, json, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sep4lib as S
OUT = sys.argv[1]; LO = float(sys.argv[2]); NAMES = sys.argv[3:]
for B in S.load_open4():
    if B['name'] not in NAMES:
        continue
    t0 = time.time(); X = B['Xf']; m = 4
    pairs = S.far_pairs(X, LO)
    rec = dict(name=B['name'], n=len(X), r=B['rf'], lo=LO)
    rec['val_COL'] = round(S.value(lambda t: S.col_test(X, t, pairs), lo=LO), 5)
    rec['val_SEP4c'] = round(S.value(lambda t: S.sep4_test(X, m, t, 0.5, pairs)[0], lo=LO), 5)
    rec['val_SEP4_1'] = round(S.value(lambda t: S.sep4_test(X, m, t, 0.0, pairs)[0], lo=LO), 5)
    rec['sec'] = round(time.time() - t0, 1)
    print(json.dumps(rec), flush=True)
    with open(OUT, 'a') as fo:
        fo.write(json.dumps(rec) + '\n')
