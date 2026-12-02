#!/usr/bin/env python3
"""simplex8 audit: replay certified leaves of a p7drive run with a given p7cert binary and compare with the recorded result.
Usage: p7audit_replay.py R0 LEAVES.jsonl BINARY OUT.jsonl [STRIDE] [OFFSET]
Runs every STRIDE-th 'cert' leaf (default all); prints counts of ok, mismatches in (ok, npatch, worst)."""
import sys, json, subprocess, time
R0S, LF, BIN, OUT = sys.argv[1:5]; STRIDE = int(sys.argv[5]) if len(sys.argv) > 5 else 1; OFF = int(sys.argv[6]) if len(sys.argv) > 6 else 0
cert = [json.loads(l) for l in open(LF)]; cert = [l for l in cert if l['leaf'] == 'cert'][OFF::STRIDE]
t0 = time.time(); out = open(OUT, 'w'); nok = 0; nmis = 0; worst = -1.0; CH = 8
for i in range(0, len(cert), CH):
    ch = cert[i:i + CH]
    inp = '%s %r %d %d %d\n' % (R0S, 1.0 / 512, 400000, 0, len(ch)) + '\n'.join(' '.join(repr(v) for v in l['lo'] + l['hi']) for l in ch) + '\n'
    res = [ln for ln in subprocess.run([BIN], input=inp, capture_output=True, text=True).stdout.strip().split('\n') if ln.startswith('box')]
    assert len(res) == len(ch), (len(res), len(ch))
    for l, ln in zip(ch, res):
        f = ln.split(); g = l['res'].split()
        ok = f[2] == '1'; nok += ok; w = float(f[4]) if ok else float('nan'); worst = max(worst, w) if ok else worst
        mis = (f[2] != g[2]) or (f[3] != g[3]) or (f[4] != g[4])
        nmis += mis
        out.write(json.dumps(dict(lo=l['lo'], hi=l['hi'], recorded=l['res'], replay=ln, mismatch=mis)) + '\n')
    out.flush()
print(json.dumps(dict(r0=R0S, binary=BIN, boxes=len(cert), certified=nok, mismatches_vs_record=nmis, max_worst_bound=worst, sec=round(time.time() - t0, 1))))
