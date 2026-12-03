"""inv.py (agent sep4): inventory of JSON point sets (keys, sizes) to build the Open4 loader."""
import json, glob, os, sys
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')
fs = sorted(glob.glob(os.path.join(ROOT, 'crux3/cert/*.json'))) + sorted(glob.glob(os.path.join(ROOT, 'crux3/ub_exact/*.json'))) + sorted(glob.glob(os.path.join(ROOT, 'crux3/ub_exact/*/*.json')))
for f in fs:
    D = json.load(open(f))
    ks = {k: (len(v) if isinstance(v, list) else (v if not isinstance(v, dict) else 'dict')) for k, v in D.items()}
    ks = {k: (str(v)[:40]) for k, v in ks.items()}
    print(os.path.relpath(f, ROOT), ks)
