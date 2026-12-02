# CERT.md — certifying a fan rule at the type-3 crux (r = 1/3): reduction and pilots (agent open3b)

Labels: PROVED, MEASURED (pilot runs, floating point), SKETCH.  Notation as in c3b.py: contacts p_k, R = 1/sqrt3,
Omega_3 = B(0, R) ∩ ⋂_k B(p_k, 1); a *central fan* F_Q has the five closed cells C_i(Q) = {x : <x, Q v_i> >= <x, Q v_j> for all j}.

## 1. Finite-family reduction — PROVED
**Lemma FF.** Let F_1, …, F_M be partitions of R^4 into five closed cells and T < 1.  Call a configuration (x_m, y_m)_{m <= M}
*blocking* if (i) x_m, y_m ∈ Omega_3, (ii) all distances among {x_m, y_m}_m ∪ {p_0, p_1, p_2} are <= 1, (iii) x_m, y_m lie in one
closed cell of F_m and |x_m − y_m| >= T, for every m.  If no blocking configuration exists, then every compact admissible crux set X
(r = 1/3) splits into five parts of diameter < T: the traces of the cells of some F_m.
*Proof.* X has diameter <= 1, lies in Omega_3 and contains the contacts.  If every F_m had a closed cell with two points of X at
distance >= T, those 2M points would be blocking.  So some F_m has none; each closed cell meets X in a compact set all of whose
distances are < T, hence of diameter < T (assign boundary points to any adjacent cell). ∎
So the compact crux at r = 1/3 with explicit margin T follows from the EXISTENCE of a finite family whose blocking system is
infeasible: 8M real variables, convex constraints (balls, pairwise distances <= 1; for fans the cell constraints are linear), a
disjunction over cells, and only M reverse-convex constraints |x_m − y_m| >= T.  (Each closed-cell trace is compact, so its diameter
is attained and < T; the traces cover X, ties go to one incident cell.)  Any T < 1 suffices for the compactness principle, so T = 0.999 is a legitimate target.
**Lemma FF\* (exact converse for central fans) — PROVED.** For T <= 1 the following are equivalent:
(a) every compact admissible crux set X has a central fan Q with no closed cell containing two points of X at distance >= T;
(b) some finite family of central fans admits no blocking configuration.
*Proof.* (b) ⇒ (a) is Lemma FF.  (a) ⇒ (b): otherwise take ε_n-nets F_n of O(4) (ε_n → 0) and blocking configurations X_n; by
Blaschke a subsequence X_n → X, compact admissible (contacts, diameter <= 1, X ⊂ Omega_3 are closed conditions).  Let Q_X be as in (a)
and Q_n ∈ F_n with Q_n → Q_X; X_n has x_n, y_n in one closed cell k_n of Q_n with |x_n − y_n| >= T; along a subsequence k_n = k,
x_n → x ∈ X, y_n → y ∈ X, |x − y| >= T and <x, Q_X(v_k − v_j)> >= 0 (closed condition) for all j, likewise y: contradiction. ∎
So finite families are not a relaxation: for fixed T the certification route is equivalent to CF0 for compact sets (closed cells);
what it needs is the existence of some infeasible finite system, not the infeasibility of a prescribed one.  Reviewer (fresh,
2026-12-02 15:14 UTC): FF and FF* sound, including T = 1; wording of §2-3 repaired below.

## 2. Pilots — MEASURED

### 2.1 Measured blocking capacity (NLP adversary blockopt.py: greedy sequential initialisation + SLSQP, maximising the shortest
far pair subject to all convex constraints; T = 0.999)
- Random families of central fans (contacts in three cells): M = 3, 6, 10, 20 blocked by the first or second start (numerically: all
  blocking pairs at distance 1 to within 1e-12; constraint violations < 1e-7).
- Blocking is robust: with every far-pair endpoint required to be >= 0.01 or 0.03 inside its cell (<x, D_k − D_j> >= δ, i.e. ≈ 0.6° /
  1.9° from all cell walls) M = 10 and M = 20 are still blocked by the first start (solver outcome).  Without δ the computed optima
  sit on cell walls; the δ-runs show the walls are not needed for these instances.
- M = 40: best shortest far pair 0.9884 after one start (337 s); runs with δ = 0.01 for M = 40, 60, 80 on AWS (blk_40/60/80).
- Designed families (famcegar.py: adversary as above, defender = best central fan found for the found configuration): blocked at
  every size up to 19 fans; each blocking configuration is easy for fans (best fan found 0.65–0.78, numerical), i.e. the adversary
  plants one near-diametral pair in a suitable cell per fan.
- DFS branch-and-bound (bb_block.py; options = (cell, direction cap), LP relaxation with lazy cuts; floating point): M = 3: blocking
  configuration found after 329 nodes; M = 6: no outcome within 40 min, although SLSQP blocks it in 1 s.

### 2.2 Measured box abstractions (CEGAR: CaDiCaL on box choices, lazy pairwise-compatibility clauses, fans added by a defender)
- Soundness test sound_sph.py: 514 real blocked cases, 0 violations.  Floating-point trap caught: a first 'UNSAT with 10 fans'
  (m = 8) came from contacts at 120.00000000000004° being declared incompatible; all comparisons now carry a 1e-9 tolerance.
- Spherical sets (cegar_sph.py, T = 0.999, threshold angle 119.80°): m = 8, 12 box-level obstruction at once; m = 16 after 2 escapes
  (120.7°); m = 20 after 16 escapes / 36 fans (121.1°, 1 h, 17 GB); m = 24 out of memory (45 GB, 210 M lazy clauses).
- Full crux (cegar4d.py, shell rho_T = 0.5167 <= |x| <= R, L radial layers): m = 8, L = 2 obstruction (1.090 vs 0.999); m = 12, L = 2
  obstruction (1.042, 28 GB, 54 min); m = 16 killed (memory).  Fake sets contain thousands of boxes.

## 3. Reading
- Certification of CF/CF0 over the full parameter space is reduced EXACTLY to the existence of a finite family with an infeasible
  blocking system (Lemmas FF, FF*).  In the tested runs every random family (M <= 20) and every greedily designed family (M <= 19)
  was blocked, the exact search gave no outcome already at M = 6, and box abstractions ran out of memory (m >= 16-24) while box-level
  obstructions persisted at m = 20.  These are outcomes of the tested runs, not lower bounds on the size of a successful family.
- Status: CF0 PARKED (unrefuted by every adversary; uncertified).  Reopen triggers: (i) a structural lemma bounding blocking
  configurations (e.g. 'k far pairs determine the cells of at most f(k) fans'); (ii) a designed family that the NLP adversary
  cannot block (then attack it with an exact solver); (iii) a non-fan rule with a provable local structure.

## 4. Structural reading (NUMERICAL, open3b + cex4)
For every admissible set built so far a Haar-random central fan is good at T = 0.999 with probability >= ~0.65 (fresh samples; UB.md),
yet every sampled random family of <= 12-16 fans is blocked by some tailored admissible set (cex4, verified).  Good rotations are
plentiful for each fixed X but a tailored X can avoid any small prescribed family.  Hence a proof of the crux through fans should be
probabilistic (Lemma UB(T): expected number of bad cells < 1) rather than a finite-family certificate (Lemma FF), whose families
would have to be very large.
