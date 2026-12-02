# uadv.py -- adversary for the U-rule (U_RULE.md): spherical crux sets with fat cells that block every rotation
# Points are circumsphere directions (unit vectors); admissible: pairwise <a,b> >= -1/2 ; partners: <a,b> = -1/2.
# Cell(a) = conv(a, {a - b : b partner}/|.|) ; a rotation Q is good iff every cell fits some U_k(Q).
import numpy as np, sys, os, time, json
from urule import in_U, haar
rng = np.random.default_rng(int(os.environ.get('SEED','1')))
NPOOL = int(os.environ.get('NPOOL','1500')); TL = float(os.environ.get('TL','10000'))
r3 = np.sqrt(3.0)
P = np.array([[1,0,0,0],[-0.5, r3/2,0,0],[-0.5,-r3/2,0,0]])   # contact directions (unit)
pts = [p for p in P]; partners = {0:[1,2],1:[0,2],2:[0,1]}
def cell_dirs(i):
    a = pts[i]; D = [a] + [(a - pts[j])/np.linalg.norm(a - pts[j]) for j in partners[i]]
    return np.array(D)
def samples(D, n=24):
    if len(D) == 1: return D
    W = rng.dirichlet(np.ones(len(D))*0.6, size=n); S = W @ D; S = np.vstack([D, S]); return S/np.linalg.norm(S,axis=1,keepdims=True)
def fits(S, Q):
    Y = S @ Q
    return any(in_U(Y, k).all() for k in range(5))
def kills_batch(S, Qs):
    # number of rotations in Qs (array nQ x 4 x 4) for which cell S fits no U_k
    if len(Qs) == 0: return 0, np.zeros(0, bool)
    Y = np.einsum('mi,qij->qmj', S, Qs)            # nQ x m x 4
    nQ, m, _ = Y.shape; Yf = Y.reshape(-1, 4)
    fit = np.zeros(nQ, bool)
    for k in range(5):
        ok = in_U(Yf, k).reshape(nQ, m).all(1); fit |= ok
    return int((~fit).sum()), ~fit
pool = [haar(rng) for _ in range(NPOOL)]
cellS = {i: samples(cell_dirs(i)) for i in range(3)}
good = [Q for Q in pool if all(fits(cellS[i], Q) for i in cellS)]
good_arr = None
print('initial good rotations', len(good), '/', NPOOL, flush=True)
def admissible(z, tol=1e-12):
    return all(z @ x >= -0.5 - tol for x in pts)
def sphere_partners(a, m):
    # random points z with <z,a> = -1/2
    e = rng.normal(size=(m,4)); e -= np.outer(e@a, a); e /= np.linalg.norm(e,axis=1,keepdims=True)
    return -0.5*a + (r3/2)*e
t0 = time.time(); rounds = 0
while good and time.time()-t0 < TL:
    rounds += 1
    best = (0, None)
    for trial in range(int(os.environ.get('NTRIAL','60'))):
        # gadget centre a (admissible), partners on its 120-degree sphere
        for _ in range(200):
            a = rng.normal(size=4); a /= np.linalg.norm(a)
            if admissible(a): break
        else: continue
        Z = [z for z in sphere_partners(a, 400) if admissible(z)]
        if len(Z) < 2: continue
        Z = np.array(Z)
        # choose a spread subset: k-means++ style farthest points, up to KP partners
        KP = int(os.environ.get('KP','5'))
        sel = [Z[rng.integers(len(Z))]]
        while len(sel) < min(KP, len(Z)):
            d = np.min([np.arccos(np.clip(Z@s,-1,1)) for s in sel], axis=0); sel.append(Z[np.argmax(d)])
        sel = np.array(sel)
        # pairwise admissibility among selected partners and a holds automatically (on the 120-sphere); check vs each other
        if np.min(sel@sel.T) < -0.5-1e-12: continue
        D = np.vstack([a, (a - sel)/np.linalg.norm(a - sel, axis=1, keepdims=True)])
        S = samples(D, 30)
        kill, _ = kills_batch(S, np.array(good))
        if kill > best[0]: best = (kill, (a, sel))
    # option B: fatten an existing point a by new partners on its 120-sphere
    for trial in range(int(os.environ.get('NTRIALB','40'))):
        ia = int(rng.integers(len(pts))); a = pts[ia]
        Z = [z for z in sphere_partners(a, 400) if admissible(z)]
        if not Z: continue
        Z = np.array(Z); KP = int(os.environ.get('KP','5'))
        cur = cell_dirs(ia)
        sel = []
        cand = Z
        for _ in range(min(KP, len(Z))):
            dirs = (a - cand)/np.linalg.norm(a - cand, axis=1, keepdims=True)
            allD = np.vstack([cur] + ([ (a - np.array(sel))/np.linalg.norm(a - np.array(sel),axis=1,keepdims=True) ] if sel else []))
            d = np.min(np.arccos(np.clip(dirs @ allD.T, -1, 1)), axis=1)
            j = int(np.argmax(d)); sel.append(cand[j]); cand = np.delete(cand, j, 0)
            if len(cand) == 0: break
        sel = np.array(sel)
        if np.min(sel@sel.T) < -0.5-1e-12: continue
        D = np.vstack([cur, (a - sel)/np.linalg.norm(a - sel, axis=1, keepdims=True)])
        S = samples(D, 30)
        kill, _ = kills_batch(S, np.array(good))
        if kill > best[0]: best = (kill, ('B', ia, sel))
    if best[1] is not None and best[1][0] == 'B':
        _, ia, sel = best[1]
        for z in sel:
            iz = len(pts); pts.append(z); partners[iz] = [ia]; partners[ia].append(iz)
            cellS[iz] = samples(cell_dirs(iz), 30)
        cellS[ia] = samples(cell_dirs(ia), 30)
        good = [Q for Q in good if all(fits(cellS[i], Q) for i in (ia, *partners[ia]))]
        print(f'round {rounds}: fatten point {ia} (+{len(sel)} partners) kills {best[0]}, good left {len(good)}, points {len(pts)}, t={time.time()-t0:.0f}s', flush=True)
        continue
    if best[1] is None or best[0] == 0:
        print(f'round {rounds}: no gadget kills any of {len(good)} good rotations -> STALL', flush=True); break
    a, sel = best[1]
    ia = len(pts); pts.append(a); partners[ia] = []
    for z in sel:
        iz = len(pts); pts.append(z); partners[iz] = [ia]; partners[ia].append(iz)
        # z may also be exactly diametral to older points: ignore (measure zero)
    cellS[ia] = samples(cell_dirs(ia), 30)
    for iz in partners[ia]: cellS[iz] = samples(cell_dirs(iz), 30)
    good = [Q for Q in good if all(fits(cellS[i], Q) for i in (ia, *partners[ia]))]
    print(f'round {rounds}: +gadget ({len(sel)} partners) kills {best[0]}, good rotations left {len(good)}, points {len(pts)}, t={time.time()-t0:.0f}s', flush=True)
np.save(f'uadv_s{os.environ.get("SEED","1")}_pts.npy', np.array(pts))
json.dump({'partners': {str(k): v for k, v in partners.items()}}, open(f'uadv_s{os.environ.get("SEED","1")}_partners.json','w'))
if not good:
    fresh = [haar(rng) for _ in range(3000)]
    ok = sum(1 for Q in fresh if all(fits(cellS[i], Q) for i in cellS))
    print('ALL POOL ROTATIONS BLOCKED; fresh rotations still good:', ok, '/ 3000', flush=True)
