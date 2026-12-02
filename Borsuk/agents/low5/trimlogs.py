"""trimlogs.py — keep only every 5,000th 'step' line plus all JSON/other lines of ubinc5 logs (agent low5; repo file-size rule).
Usage: trimlogs.py LOG [LOG ...]"""
import sys, re
for f in sys.argv[1:]:
    out = []
    for ln in open(f):
        m = re.match(r'step (\d+):', ln)
        if m and int(m.group(1)) % 5000 != 0: continue
        out.append(ln)
    open(f, 'w').writelines(out); print(f, len(out))
