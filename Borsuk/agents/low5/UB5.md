# UB — a research track's union-bound target, tested on five contacts (agent a research track)

Labels: PROVED (cited), CERTIFIED (exact set + named verifier), NUMERICAL (all E values are Monte Carlo ESTIMATES over Haar-random
rotations; standard error ≈ 0.01 at 5,000–10,000 rotations unless stated). Fans: central regular simplex fans, apex o, Q ∈ O(4)
Haar-random; a cell is bad for X at T if it contains x, y ∈ X with |x − y| ≥ T; E_T(X) = E_Q[#bad cells]. Agent ub owns the general
rigorous UB machinery; this note only reports five-contact tests.

## Statements used [PROVED, open3b UB.md / ROW.md; ub M1.md]
- UB(T): E_T(X) < 1 for a compact admissible X ⇒ some fan splits X into five parts of diameter < T (contact-free).
- Dini/Blaschke: UB(1) on a compact family ⇒ UB(T₀) for one T₀ < 1 there. Limits of five-contact sets MAY lose contacts (become four-
  or three-contact sets with the same ball), so the closed family is contact-free.
- ub's Theorem M1-T: every compact X, diam X ≤ 1, r ≤ 0.301: E_T(X) ≤ 0.686 at T = √0.999 (explicit; replaces Theorem E's δ).

## Five-contact adversaries [NUMERICAL]
ubinc5.py (open3b's ubinc.py with five contacts), worst fresh estimates of E_0.999 by configuration:
| r | configuration | E_0.999 | P(good fan) |
|---|---|---|---|
| 0.31 | regular | 0.004 | 0.996 |
| 0.32 | fan-adversarial (d = 0.115) | 0.057 | 0.944 |
| 1/3 | bulk / near-regular (warm chain) | 0.228 / 0.369 | 0.79 / 0.70 |
| 0.345 | fan-adversarial (warm chain) | 0.548 | 0.56 |
| 0.355 | regular / power-adversarial | 0.539 / 0.569 | 0.57 / 0.54 |
| 0.36 | power-adversarial (warm chain) | 0.758 | 0.45 |
| 0.37 | regular / fr037 | 0.641 / 0.710 | 0.49 / 0.48 |
| 0.3705 | light DRq (d = 0.024) | 0.673 | 0.49 |
| 0.371 | DRq | 0.828 | 0.41 |
| 0.372 | DRq, warm chain (3 restarts) | 0.926 (float set) | 0.37 |
| 0.3727 | regular, warm chain | 0.818 | 0.42 |
| 0.375 / 0.3795 | fan-adversarial / regular | 0.734 / 0.679 | 0.45 / 0.45 |
Four contacts (regular tetrahedron, closure members): 0.301 (0.345), 0.570 (0.36), 0.794 (0.37), 0.840 (0.372), 0.670 (0.374).
Fan-blocking CEGAR sets (19 sets) give ≤ 0.28 at T = 0.999 but up to 2.35 at T = 0.95.
Exact versions (CERTIFIED geometry, exactverify5.py; estimates in exact/README.md): the r = 0.372 warm-chain set ub_drq0372_w3.json has
E_0.999 ≈ 0.911 and E_0.99 ≈ 1.237; six exact sets (r = 0.36–0.3727) have estimated E_0.99 > 1. So on these named sets the union bound
gives no fan at T = 0.99, although 29–32 % of rotations still split them.

## Calibration: the union bound is lossy (bestfan_set.py, NUMERICAL)
Best fan (rotation + apex) found on UB-adversarial sets: 0.752 (exact r = 0.372 set with E_0.999 ≈ 0.88), 0.739 (0.345), 0.779 (0.36),
0.820 (1/3). Fans chosen per K reached ≤ 0.92 on every five-contact adversary tested.

## Exact-unit-pair (E_1) adversaries [CERTIFIED geometry (exactstar5.py, reviewer); E_1 NUMERICAL estimates]
Contact stars alone: E_1 ≈ 0.782 ± 0.005 at r = 0.372 (star2_drq0372.json); stars + eight point–point pairs 0.805 ± 0.006; polished
0.806 ± 0.004; 0.66–0.69 at 0.36–0.3727; 0.367 at 0.345; 0.167 at 1/3. Float-only runs near 3/10: 0 (r = 0.305: no captured rotation in
6,000), 0.0003 (0.31), 0.02 (0.32). Training-sample gains of the local search (0.80 → 0.88) did not survive fresh rotations: no further
gain was established. Anatomy (ubanat.py, r = 0.372 set with 1,318 non-contact points): points near (not on) one or two unit spheres
S(p_a, 1), stars at two contacts, pair angles 110.0°–147.7°; at r = 1/3 mostly circumsphere points at ≈ 120°.

## Five-contact structure (NUMERICAL)
- X-independent full-star bound Σ_a q_a (starcap.py; q_a = P(the cell of p_a meets S_a = {x : |x − p_a| = 1, |x|² ≤ r, |x − p_b| ≤ 1})):
  0.464 (1/3), 0.873 (0.345), 1.188 (0.36), 1.35 (0.372), 1.40 (0.3744): an upper estimate of the star part without compatibility
  between star points; the star cap has diameter > 1 for r > 1/3.
- Non-star part (treeub5ns.py, unit pairs only between non-contact points, ≈ 145 pairs): 0.133 (1/3), 0.437 (0.36), 0.521 (0.372).
  Combined adversaries: 0.806 at 0.372 (the two parts hit largely the same rotations).
- Single-pair capture probability (pgamma.py, 4·10⁶ samples): p(γ) = 0.0552 (104.5°), 0.0368 (108.5°, γ_min at r = 0.3795), 0.0281
  (110.6°, r = 0.37), 0.0200 (112.9°, r = 0.36), 0.0135 (115°), 0.0032 (120°, r = 1/3); γ_min(r) = arccos((2r − 1)/(2r)).

## Refutation criterion
UB(1) fails at radius r iff some compact admissible X has E_1(X) ≥ 1; a certified refutation needs a certified lower bound on that
Haar expectation (e.g. boxes in O(4) certified bad), feasible only if the estimate is well above 1.
Files: rotmeasure5.py, ubinc5.py, starub5.py, treeub5.py, treeub5ns.py, starpolish.py, starcap.py, pgamma.py, bestfan_set.py,
ubanat.py, e1measure.py, jobs_ub*.txt, jobs_star*.txt, aws/ub5*.log, aws/*.npz, aws/*_X.npy (gitignored).
