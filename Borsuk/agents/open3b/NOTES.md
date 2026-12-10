# a research track notes — the type-3 crux (r = 1/3) after Lemma X: margins, rule families (agent a research track, 2026-12-02)

Labels: PROVED, CERTIFIED (exact/interval, script), NUMERICAL. Library: c3b.py (crux/open3 convention: contacts at 90/210/330 deg in W = (x1,x2), R = 1/sqrt3, Pi = (x3,x4)).
Coordinates: A_k(x) = 1 - |x - p_k|^2 >= 0, delta = 1/3 - |x|^2 >= 0, nu = sqrt2 b. Lorentz identity (PROVED, one line from
Sum mu = 1): 1 - |x - y|^2 = <A, A'> + <nu, nu'> - 3 delta delta'; so V(x) = (A, nu, sqrt3 delta) lies on <V,V>_L = 1 with the null form
<V, (1,1,1,0,0,sqrt3)>_L = 1, A >= 0, and diametral pairs are L-orthogonal. Spherical points: w = (mu, nu) unit in R^5, mu in the simplex,
non-obtuse set (<w,w'> >= 0), diametral = orthogonal.

## 1. How much room is there? (beta5 = least possible max class diameter of a 5-split)
- PROVED: T* >= sqrt(2/3) = 0.8165 for the crux. Two-triangle set {p, q, r, t1, t2, t3}, t_k = (0, 0, R cos 120k, R sin 120k): admissible
  (|t_k| = R, |t_k - v| = sqrt(2/3), each triangle has side 1); any 5-colouring puts some contact with some t_k (pigeonhole: 6 points, the
  two triangles are cliques), distance sqrt(2/3). So no rule, however X-dependent, has margin > 18.4 % at the crux.
- NUMERICAL: largest beta5 found for finite admissible sets: 0.841 (cex4 dcegar sets, 349-721 points: 0.766-0.841); simulated annealing
  over 12/20/40 free points (anneal.py): 0.714 / 0.816 / 0.815 (converges to two-triangle-type cores); adversarial sets against rigid rules: 0.72.
  So finite crux sets have ~16 % room; fixed partitions of Omega_3 have < 2.01 % (crux band barrier). The gap is all X-dependence.
- NUMERICAL: in every instance the max-margin colouring's classes have circumradius <= 0.48 (t_meb.py): consistent with a 5-ball cover of
  radius < 1/2 (conjecture BC5 below).

## 2. Structure of near-optimal colourings (NUMERICAL)
- Three contact classes (each a macroscopic region around one contact, all b-directions, max distance to its contact 0.7-0.84) and two
  Pi-sector classes (far points, b-angle ranges ~120-150 deg); the remaining far b-directions are split between contact classes by
  W-position ('join' structure S^3 = S^1_W * S^1_Pi; t_vis.py on dc_0.97_s6).
- Best simplex fans (apex c, rotation Q; fan_test.py, fan_struct.py) reach 0.82-0.90 on all instances (optimal 0.77-0.84): apex within
  0.2 of 0, three simplex directions near p, q, r (tilted into Pi), two directions mostly in Pi ('contact-aligned fans').

## 3. Rigid X-dependent families fail (NUMERICAL, adversaries; exact certificates not yet made)
- RJ(alpha): non-far points (join angle psi < 35 deg) by W-sector, far points by b-sector [alpha, alpha+120) -> 4th class, next 120 -> 5th,
  rest -> contact class of W-sector; only alpha X-dependent. rj_adv.py: admissible 44-point set blocks all 72 rotations at 0.97 (its own
  beta5 is 0.726). RJ6 (rest split into three 60-deg sub-sectors with a permutation of contacts): blocked at 0.97 by 14 points (far
  partners of a contact land in its class).
- Fixed pieces of RJ are safe: non-far W-sector regions have diameter 0.75/0.81/0.85/0.88/0.92 for psi0 = 20/30/35/40/45 deg; far
  b-sectors of width 90 deg have diameter 0.96-0.98 (psi0 = 30-40); width 120 deg: 1.05 (t_nonfar.py, t_far.py; Nelder-Mead, numerical).
  Conflicts of a contact class are crown points (near the contact, |b| ~ 0.15-0.3) against far points with opposite b (conflicts.py).
- Simplex fans (10 parameters) resist the fan adversary (fan_adv.py): best fan 0.9145 after 300 added points at target 0.95;
  0.922 after 390 points at target 0.93 (running).

## 4. Why small contact classes cannot work (PROVED, short)
- Compact spherical sets, blow-up at a contact v: spherical y -> v has y - v = theta R e + O(theta^2) with e in Pi (the W-part is second
  order because the triangle's 60-deg cone at v meets the sphere's tangent space only in Pi). Polarity: if e is a tangent direction of X at
  v (limit of directions), every exact partner z of v has <e, nu(z)> >= 0 (from <w(y), w(z)> = theta <e, nu(z)> + O(theta^2) >= 0).
- Double blow-up: y = p + theta R e, z = q + theta' R e' (spherical) are diametral to leading order iff theta^2 + theta'^2 + 4 theta theta' <e, e'> = 0
  (needs <e,e'> <= -1/2; scale ratio theta'/theta in [2 - sqrt3, 2 + sqrt3]). So near-contact points of two contacts are diametral at all scales
  with bounded ratio: a rule whose contact classes shrink to the contacts needs exclusion radii eps_p >= (2+sqrt3)^{+-1} eps_q cyclically
  (critical, as crux found for TRI2); and the two-triangle set forces some contact class to reach distance sqrt(2/3) from its contact.
