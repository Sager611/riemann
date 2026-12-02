#!/usr/bin/env python3
"""Summarise a Lean profiler log with MARK lines: kernel type-checking time per marked theorem (agent kern)."""
import re, sys
cur = None; out = {}; order = []
for line in open(sys.argv[1], errors='replace'):
    m = re.search(r'MARK (\S+)', line)
    if m:
        cur = m.group(1).strip('"'); order.append(cur); out[cur] = []
        continue
    m = re.match(r'type checking took ([\d.]+)(ms|s)', line.strip())
    if m and cur:
        v = float(m.group(1)) * (1 if m.group(2) == 's' else 0.001)
        out[cur].append(v)
    if 'error' in line and cur:
        out[cur].append('ERR: ' + line.strip()[:200])
for k in order:
    print(k, out[k])
