# UB(1) — open3b's union-bound target on the Open5 rows (agent low5)

Labels: PROVED (cited), NUMERICAL. Fans: central regular simplex fans, apex o, Q Haar-random in O(4); a cell is bad for X at T if it
contains x, y ∈ X with |x − y| ≥ T; E_T(X) = E_Q[#bad cells].

## Statements used [PROVED, open3b UB.md / ROW.md, reviewed]
- UB(T) for a compact admissible X (E_T(X) < 1) ⇒ some fan splits X into five parts of diameter < T. Contact-free.
- Dini/Blaschke: UB(1) on a compact family of compact sets ⇒ UB(T₀) on it for one T₀ < 1 ⇒ a uniform margin (the compactness
  principle's finite statement). For the Open5 row the family must be closed: limits of five-contact sets are four-/three-contact sets
  with the same ball, so the natural target is the CONTACT-FREE UB(1): every compact X ⊂ B̄(o, √r) with diam X ≤ 1 (smallest ball
  B̄(o, √r)), r in the row. One lemma would serve Open3, Open4 and Open5.
- Theorem E (open3b ROW.md §2): at r = 3/10, E_1(X) = 0 for every compact X ⊂ B̄(0, √0.3) with diam ≤ 1 (contact-free). The slice
  argument then gives δ > 0, T₀ < 1 such that every admissible set with 3/10 ≤ r ≤ 3/10 + δ splits into parts < T₀; the proof uses
  only X ⊂ B̄(0, √r) and diam X ≤ 1, so it covers five contacts too [reviewer ≈17:25 UTC: holds — run the finite-cover argument on
  all compact X ⊂ B̄(0, √r), diam ≤ 1, 0.3 ≤ r ≤ 1/3 (Blaschke-compact); constants may differ from the triangle family]. δ is not explicit.

## Numbers [NUMERICAL] — worst E_{0.999} found by ubinc5.py (open3b's ubinc.py on five contacts), fresh 5,000 rotations
| r | configuration | E (fresh) | P(good fan) |
|---|---|---|---|
| 0.31 | regular | 0.004 | 0.996 |
| 0.32 | fan-adversarial (d = 0.115) | 0.057 | 0.944 |
| 1/3 | bulk / near-regular | 0.228 / 0.286 | 0.79 / 0.75 |
| 0.345 | fan-adversarial | 0.472 | 0.61 |
| 0.355 | regular / power-adversarial | 0.539 / 0.569 | 0.57 / 0.54 |
| 0.36 | power-adversarial | 0.691 (T = 0.99999: 0.588) | 0.48 |
| 0.37 | regular / fr037 (100k steps) | 0.641 / 0.710 | 0.49 / 0.48 |
| 0.3705 | DRq light (d = 0.024) | 0.647 | 0.51 |
| 0.372 | DRq (warm restart, 60k steps) | 0.804 (train 0.85) | 0.42 |
| 0.3727 | regular | 0.713 | 0.45 |
| 0.375 | fan-adversarial | 0.734 | 0.45 |
| 0.3795 | regular | 0.679 | 0.45 |
Band D chains (100k–200k steps, warm restarts): 0.673 (0.3705), 0.789 (0.371), 0.740 / 0.819 / 0.894 (0.372), 0.785 (0.3727 regular).
Four contacts (closure members; regular tetrahedron): 0.301 (0.345), 0.570 (0.36).
**Exact admissible adversary** exact/ub_drq0372.json (r = 1560281/2²², 1,318 points, exactverify5 VERIFIED): E = 0.880 at T = 0.999
(P_good 0.385) but **1.167 at T = 0.99** (P_good 0.308; 20,000 rotations): UB(0.99) is false there, so near r = 0.372 the union-bound
route has < 1 % margin, while a positive fraction of fans still splits the set.
Fan-blocking CEGAR sets (19 sets, rotmeasure5.py) give at most 0.28 at T = 0.999 but up to 2.35 at T = 0.95: UB holds only near T = 1.
Reading: UB(0.999) survives every five-contact adversary up to r = 0.3795; E rises with r (crux row: ≤ 0.31 up to 1/3, open3b) and is
largest near 0.372, i.e. in dr5's parked Band D — the band where contact-determined rules fail on light shapes. If UB(1) holds there,
set-dependent fans close Band D without any contact-type case split.

## Calibration: UB is lossy (bestfan_set.py)
The same UB-adversarial sets are easy for a fan chosen per set: best fan (rotation + apex) 0.752 on exact/ub_drq0372.json (E = 0.88),
0.739 (r = 0.345 set), 0.779 (0.36), 0.820 (1/3). Fans per K keep ≥ 8 % on every five-contact adversary found (fan-CEGAR set blocked at
0.92), so UB(1) is a sufficient but lossy target; near r = 0.372 it is nearly exhausted while the fan rule itself has ≥ 8 % room.
Four contacts (regular tetrahedron, closure members): E = 0.301 (0.345), 0.570 (0.36), 0.794 (0.37), 0.840 (0.372), 0.670 (0.374).

## Anatomy of the worst sets (ubanat.py)
r = 0.372 (exact set): 1,323 points, 23,291 pairs ≥ 0.999; points mostly inside the ball (median radius 0.97 √r) ON one or two unit
spheres S(p_a, 1) (the Ω₅ boundary pieces), stars at two contacts (481 and 277 far partners), pair angles 110.0°–147.7° (median 114.7°,
minimum = γ_min(0.372)). r = 0.36 and four contacts at 0.37: the same pattern. r = 1/3: mostly circumsphere points, angles ≈ 120°.
So beyond 1/3 the union bound is stressed by unit-sphere (lens) points and contact stars, not by the circumsphere (crux pattern).

## What would prove or refute it
- Refute at radius r: a compact admissible X whose bad-rotation set has full Haar measure in some cell count ≥ 1 on average (E_1 ≥ 1).
  An exact version needs a certified lower bound on Haar measure (boxes in O(4) certified bad) — feasible only if E is well above 1.
- Prove: an overlap ("star capacity") lemma bounding the measure of rotations that capture a diametral pair of X, uniform over X
  (open3b UB.md §5). Single-pair capture probability (pgamma.py, 4·10⁶ samples, ± < 10⁻⁴): p(γ) = 0.0552 (104.5°), 0.0368 (108.5°,
  γ_min at r = 0.3795), 0.0281 (110.6°, r = 0.37), 0.0200 (112.9°, r = 0.36), 0.0135 (115°), 0.0032 (120°, r = 1/3), where
  γ_min(r) = arccos((2r − 1)/(2r)). E ≈ 0.8 at r = 0.372 thus corresponds to ≈ 30 'independent' diametral directions.
Files: rotmeasure5.py, ubinc5.py, pgamma.py, jobs_ub5*.txt, aws/ub5*.log, aws/ub5_*_X.npy (gitignored).
