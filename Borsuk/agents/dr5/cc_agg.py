"""Aggregate the exact cover check (aws/cc + re-checks aws/cc3 [+ local]) per slice (agent dr5).  Usage: cc_agg.py DIR1 [DIR2 ...] NBOX"""
import sys, glob, json, re, collections
dirs = sys.argv[1:-1]; NBOX = int(sys.argv[-1])
st = collections.defaultdict(dict)
for d in dirs:
    for f in sorted(glob.glob(d + '/s_*.jsonl')):
        m = re.match(r'.*/s_([0-9.]+)_([0-9.]+)(?:_\d+)?\.jsonl', f); key = (m.group(1), m.group(2))
        for l in open(f):
            J = json.loads(l); prev = st[key].get(J['i'])
            if prev is None or prev.startswith('FAIL'): st[key][J['i']] = J['status']   # later dirs override failures
allok = True
for key in sorted(st, key=lambda k: float(k[0])):
    c = collections.Counter(v.split(' ')[0] if not v.startswith('ok-split') else 'ok-split' for v in st[key].values())
    miss = NBOX - len(st[key]); fails = [i for i, v in st[key].items() if v.startswith('FAIL')]
    ok = miss == 0 and not fails; allok &= ok
    print('slice %s-%s: boxes %d, %s, missing %d, FAIL %s -> %s' % (key[0], key[1], len(st[key]), dict(c), miss, fails[:5], 'VERIFIED' if ok else 'NOT VERIFIED'))
print('ALL SLICES VERIFIED' if allok and len(st) == 15 else 'INCOMPLETE')

