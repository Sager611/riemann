"""drqscan.py — scan of fat DRq configurations for contact-determined central fans (agent low5). NUMERICAL.
Random walk (Metropolis, uniform target) over five-contact configurations at r inside DRq with d >= d0, started from START; every
THIN steps the best fan is evaluated (fanadv.best_fan, light search); the worst configurations are saved to seed the adversary.
Usage: drqscan.py START.json r N d0 seed OUTPREFIX [THIN=25] [SIG=0.03]"""
import numpy as np, sys, json, time
sys.path.insert(0, '.')
import frontier; frontier.REGION = 'DRq'
START = sys.argv[1]; R_REQ = float(sys.argv[2]); N = int(sys.argv[3]); D0_REQ = float(sys.argv[4]); SEED = int(sys.argv[5]); OUT = sys.argv[6]
THIN = int(sys.argv[7]) if len(sys.argv) > 7 else 25; SIG = float(sys.argv[8]) if len(sys.argv) > 8 else 0.03
sys.argv = [sys.argv[0], START, '0', str(SEED)]
src = open('fanadv.py').read().split('v, warm = best_fan(P, [])')[0]
exec(src)
r = R_REQ; R = np.sqrt(r); d0 = D0_REQ; rng = np.random.default_rng(SEED + 1000)
def ok(P):
    Q = ((P[:, None] - P[None]) ** 2).sum(2)
    return Q.max() <= 1 and bary0(P).min() > 0 and frontier.in_DRp(P, r) and frontier.dist_boundary(P) >= d0
P = frontier.project(np.array(json.load(open(START))['P']), R)
assert ok(P), 'start not feasible'
t0 = time.time(); res = []; acc = 0; steps = 0
while len(res) < N:
    for _ in range(THIN):
        Pn = frontier.project(P + SIG * rng.normal(size=P.shape), R); steps += 1
        if ok(Pn): P = Pn; acc += 1
    v, _ = best_fan(P, [], nrand=120, fev=150)
    res.append((v, P.copy()))
    print(json.dumps({'k': len(res), 'fan': round(v, 5), 'd': round(frontier.dist_boundary(P), 4), 'lam_min': round(float(bary0(P).min()), 4), 'acc': round(acc / steps, 3), 'sec': round(time.time() - t0)}), flush=True)
res.sort(key=lambda t: -t[0])
for i, (v, Pw) in enumerate(res[:3]):
    json.dump({'r': r, 'P': Pw.tolist(), 'note': f'drqscan worst {i}: fast fan {v:.5f}'}, open(f'{OUT}_{i}.json', 'w'))
print(json.dumps({'r': r, 'd0': d0, 'start': START, 'N': N, 'worst': [round(v, 5) for v, _ in res[:5]], 'sec': round(time.time() - t0)}))
