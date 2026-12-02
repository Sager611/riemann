import glob, json
tot = 0; n = 0; mx = 0
for f in glob.glob('Borsuk/agents/dr5/aws/cc/s_*.jsonl'):
    for l in open(f):
        try: J = json.loads(l)
        except Exception: continue
        t = J.get('t', 0) or 0; tot += t; n += 1; mx = max(mx, t)
print('cc1 boxes', n, 'total CPU s', round(tot), 'h', round(tot / 3600, 1), 'max box s', round(mx))
tot = 0; n = 0
for f in glob.glob('Borsuk/agents/dr5/aws/ccB/s_*.jsonl'):
    for l in open(f):
        try: J = json.loads(l)
        except Exception: continue
        tot += J.get('t', 0) or 0; n += 1
print('ccB boxes', n, 'total CPU s', round(tot), 'h', round(tot / 3600, 1))
