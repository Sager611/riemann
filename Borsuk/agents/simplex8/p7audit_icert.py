#!/usr/bin/env python3
"""simplex8 audit: run the INDEPENDENT certifier icert on the 'cert' leaves of a p7drive run.
A box that icert cannot certify within the patch budget is split (midpoint of its widest coordinate) up to DEPTH times;
the original leaf counts as independently certified iff all its sub-boxes are certified.
Usage: p7audit_icert.py R0 LEAVES.jsonl OUT.jsonl STRIDE OFFSET [MAXP] [DEPTH]"""
import os, sys, json, subprocess, time
R0S, LF, OUT = sys.argv[1], sys.argv[2], sys.argv[3]; ST, OF = int(sys.argv[4]), int(sys.argv[5])
MAXP = int(sys.argv[6]) if len(sys.argv) > 6 else 3000000; DEPTH = int(sys.argv[7]) if len(sys.argv) > 7 else 3
BIN = os.environ.get('ICERT_BIN', 'Borsuk/agents/simplex8/p7audit/icert')
C = [json.loads(l) for l in open(LF)]; C = [l for l in C if l['leaf'] == 'cert'][OF::ST]
def run(boxes):
    inp = '%s %r %d %d\n' % (R0S, 1.0 / 2048, MAXP, len(boxes)) + '\n'.join(' '.join(repr(v) for v in list(lo) + list(hi)) for lo, hi in boxes) + '\n'
    out = [ln.split() for ln in subprocess.run([BIN], input=inp, capture_output=True, text=True).stdout.strip().split('\n') if ln.startswith('box')]
    assert len(out) == len(boxes); return out
t0 = time.time(); f = open(OUT, 'w'); nok = 0; npatch = 0; nsplit = 0
for l in C:
    todo = [(tuple(l['lo']), tuple(l['hi']), 0)]; ok = True; pt = 0; worst = -1.0
    while todo:
        lo, hi, dep = todo.pop()
        r = run([(lo, hi)])[0]; pt += int(r[3])
        if r[2] == '1': worst = max(worst, float(r[4])); continue
        if dep >= DEPTH: ok = False; break
        k = max(range(10), key=lambda i: hi[i] - lo[i]); m = (lo[k] + hi[k]) / 2; nsplit += 1
        todo.append((lo, hi[:k] + (m,) + hi[k + 1:], dep + 1)); todo.append((lo[:k] + (m,) + lo[k + 1:], hi, dep + 1))
    nok += ok; npatch += pt
    f.write(json.dumps(dict(lo=l['lo'], hi=l['hi'], icert_ok=ok, patches=pt, worst=worst)) + '\n'); f.flush()
print(json.dumps(dict(r0=R0S, leaves=len(C), independently_certified=nok, patches=npatch, splits=nsplit, sec=round(time.time() - t0, 1))))
