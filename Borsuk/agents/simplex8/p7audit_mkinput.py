#!/usr/bin/env python3
"""simplex8 audit: write a box list (JSONL) and a p7cert/p7probe stdin file for a subset of 'cert' leaves.
Usage: p7audit_mkinput.py R0 LEAVES.jsonl OUTPREFIX STRIDE OFFSET MAXBOX"""
import sys, json
R0S, LF, OUT = sys.argv[1], sys.argv[2], sys.argv[3]; ST, OF, MX = int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6])
C = [json.loads(l) for l in open(LF)]; C = [l for l in C if l['leaf'] == 'cert'][OF::ST][:MX]
with open(OUT + '.boxes.jsonl', 'w') as f:
    for l in C: f.write(json.dumps(dict(lo=l['lo'], hi=l['hi'], res=l['res'])) + '\n')
with open(OUT + '.in', 'w') as f:
    f.write('%s %r %d %d %d\n' % (R0S, 1.0 / 512, 400000, 0, len(C)))
    for l in C: f.write(' '.join(repr(v) for v in l['lo'] + l['hi']) + '\n')
print(len(C), 'boxes ->', OUT)
