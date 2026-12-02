"""starcap.py — full-star capture probabilities for five contacts (agent low5; NUMERICAL): q_a = P_Q(the closed cell of a Haar-random
central fan containing p_a also contains a point of the FULL admissible star region S_a = {x : |x - p_a| = 1, |x|^2 <= r, |x - p_b| <= 1})
— an X-independent upper bound for the star part of E_1 (any admissible X's star at contact a lies in S_a). Prints q_a, sum_a q_a and
P(some contact's cell meets its star). Usage: starcap.py CONF.json NROT NSTAR seed"""
import sys, json, numpy as np
J = json.load(open(sys.argv[1])); P = np.array(J['P'], float); r = float(J['r']); NROT, NS = int(sys.argv[2]), int(sys.argv[3])
rng = np.random.default_rng(int(sys.argv[4])); R = np.sqrt(r)
E5 = np.eye(5) - 0.2; U_, S_, Vt = np.linalg.svd(E5); V5 = U_[:, :4] * S_[:4]; V5 /= np.linalg.norm(V5, axis=1, keepdims=True)
stars = []
for a in range(5):
    w = -P[a] / R; cth = rng.uniform(1 / (2 * R), 1, size=(NS * 4, 1)); U = rng.normal(size=(NS * 4, 4)); U -= (U @ w)[:, None] * w
    U /= np.linalg.norm(U, axis=1, keepdims=True); U = cth * w + np.sqrt(1 - cth ** 2) * U; Z = P[a] + U
    ok = (Z * Z).sum(1) <= r
    for b in range(5):
        if b != a: ok &= ((Z - P[b]) ** 2).sum(1) <= 1
    stars.append(Z[ok][:NS])
q = np.zeros(5); anyb = 0; cnt = np.zeros(NROT)
for s in range(0, NROT, 200):
    m = min(200, NROT - s); M = rng.normal(size=(m, 4, 4)); Qs, Rs = np.linalg.qr(M); Qs = Qs * np.sign(np.diagonal(Rs, axis1=1, axis2=2))[:, None, :]
    DS = np.einsum('kd,ned->nke', V5, Qs)
    hit = np.zeros((m, 5), bool)
    for a in range(5):
        ca = np.argmax(np.einsum('d,nkd->nk', P[a], DS), 1)                       # cell of p_a (generic: unique)
        cz = np.argmax(np.einsum('pd,nkd->npk', stars[a], DS), 2)                   # cells of the star sample
        hit[:, a] = (cz == ca[:, None]).any(1)
    q += hit.sum(0); anyb += int(hit.any(1).sum()); cnt[s:s + m] = hit.sum(1)
q /= NROT
print(json.dumps({'conf': sys.argv[1], 'r': r, 'star_sizes': [len(sg) for sg in stars], 'q_a': [round(float(t), 4) for t in q], 'sum_q': round(float(q.sum()), 4), 'P_any': round(anyb / NROT, 4)}))
