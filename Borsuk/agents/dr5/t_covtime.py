import glob, json
for sub in ('cov7B', 'cov7C', 'cov7'):
    tot = 0; n = 0; nok = 0
    for f in glob.glob('Borsuk/agents/dr5/aws/%s/s_*.jsonl' % sub):
        for l in open(f):
            try: J = json.loads(l)
            except Exception: continue
            tot += J.get('t', 0) or 0; n += 1; nok += bool(J.get('ok'))
    print(sub, 'boxes', n, 'feasible', nok, 'CPU h', round(tot / 3600, 2))
