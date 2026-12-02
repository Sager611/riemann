WORKING
2026-12-02 18:46 UTC (date -u)
Node: type-3 crux Open3 (m = 3 contacts), row 0.3 <= r <= 1/3, crux point r = 1/3 (equilateral).  Goal (BRIEF): X-dependent 5-colouring
rule with a uniform margin T* < 1 for all finite admissible sets, or an exact obstruction.

HEADLINE: no proof, no counterexample.  Open3 is reduced (PROVED) to ONE statement UB(1) — for every compact admissible X at every
(r, triangle) of the row, a Haar-random central simplex fan has on average < 1 closed cell containing a diametral pair of X — and UB(1)
is PROVED at r = 0.3 (Theorem E, giving the uniform split on 0.3 <= r <= 0.3 + δ, δ not explicit).  NUMERICALLY UB(1) holds with
room: the strongest sets give E ≈ 0.38 (T 0.999; the contact star), E rises monotonically with r and peaks at the equilateral point.
Answer to review 1617 (b) 'can compatible far pairs block every rotation?': NUMERICALLY NO (blocked measure <= 0.39 of O(4) on every
set built by 6 adversary families); RIGOROUSLY OPEN.  Finite-family certificates (Lemma FF) are infeasible at the needed resolution,
and low-dimensional fan families are cheap to block.

PROVED (reviewed unless marked):
- ROW.md: F1 same-cell angle <= arccos(−2/3); F2 same-cell |x−y|^2 <= (10/3)r; F3 B_T(X) closed, decreasing, E_T upper semicontinuous;
  F4 diametral pairs = 1-Lipschitz image of a subset of S^3.  Theorem E (r = 0.3: E_1(X) = 0 for every compact X; uniform split on
  [0.3, 0.3 + δ]).  Row reduction: UB(1) on the whole compact parameter space (r, triangle, X) => one uniform margin T_0 < 1 for Open3.
- CERT.md Lemma FF (finite family without blocking configuration => split with margin T) and FF* (for central fans this is exact).
- UB.md: UB(T) => compact crux; E = 5·P(one cone bad); UB(1) => UB(T_0) (Dini); contact star X_0 admissible; cell angle bound;
  shell bound rho(T) (cex4).  Symmetric fans (alpha = 0) never capture contact pairs (one line, UB.md; unreviewed, elementary).
- BARRIERS.md (exact, Q(sqrt3)): beta5(C15*) = sqrt(2/3); fat contact cells fail; quarter rules on crowns force >= 0.9774.
NUMERICAL (outcomes of tested runs; estimates, not bounds):
- E[#bad cells] (fresh Haar samples) at T 0.999: contact star 0.378 (0.2025 = q*(120°) from (p_0, ·) pairs + Σ_0 antipodal pairs);
  cell-targeting adversary 0.28-0.33 from scratch, 0.384 when started from the star (1,912 points), 0.281 after 120,000 steps at
  T 0.99999.  Row (T 0.999): r 0.30: 0.000; 0.31: 0.006; 0.32: 0.07/0.08 (eq/iso); 0.325: 0.14 eq, 0.15/0.11 iso; 0.33: 0.25 eq,
  0.17/0.19 iso; 1/3: 0.31.  Adversarial captures are spread (Σ p(angle) over far pairs = 3-8 vs E 0.3; <= 1 % of bad cells per hub).
- Best central fan = t(X) on every certified T* set (max 0.9036, cex4 cb_r333_f; >= 0.902793 DRAT on tstar_r333); fans beat the exact
  optimum beta5 by 0.007-0.046 on large adversarial sets (fan_vs_beta.py).
- Blockable families (blocking configurations float-verified): random families of 3-20 (mine) / 8-16 (cex4) fans at T 0.999; Π-rotation
  families of the symmetric fan, 3-48 equally spaced members (T 0.999, first starts); 60/72 members: not blocked after 1-2 starts
  (best 0.966-0.997); continuum Π-rotation family: adversary sets cover 75-78 % of the circle.
- Box-CEGAR certificates: spherical m = 20 obstruction after 36 fans (v1), v2 still escaping after 100 fans; m = 24 out of memory;
  full crux m = 12 obstruction.  Box size needed for T = 0.999 is far below reach (CERT.md §3).
PREDICTIONS (written before runs): P-M half-wrong; P-CAP void; P-UB holds; P-SYM holds except alpha = 0 at T 0.99999 (E 1.09);
  P-SYMBLK failed (stop trigger fired); P-STAR holds; P-SAT holds; P-ROWISO: iso values lower than equilateral (0.07-0.085 at
  r = 0.33, outside the predicted ±0.05, trigger not fired); P-CAPSYM: M = 36, 48 blocked as predicted, M = 60, 72 pending.
OPEN (what would finish Open3): a proof of UB(1) (or of the weaker 'some central fan has no closed cell holding a diametral pair')
  for all compact admissible X along the row.  Extremal structures to beat: the contact star (0.2025 + internal pairs) and spread
  3-parameter families of near-diametral shell pairs.  Explicit δ in Theorem E is also open.
Suggested NOGO lines: (1) 'Finite central-fan families: blockable up to 48 members (Π-rotations) / 20 (random) at T 0.999; FF
  certificates need box sizes ~1e-3 (CERT.md)'; (2) 'Rows of Open3 are not related by monotone transport; UB(1) must hold at every
  (r, triangle) (ROW.md §3)'.  Suggested TREE line for P6/Open3: 'Open3 ⟸ UB(1) on the row (PROVED); UB(1) proved at r = 0.3,
  numerically E <= 0.39 at r = 1/3 (open3b)'.
Files: ROW.md, UB.md, CERT.md, BARRIERS.md, NOTES.md; code: c3b.py, crown_exact.py, eval_central.py, rot_measure.py, ubinc.py,
  ubinc_r.py, ubinc_sym.py, sym_fan.py, sym_diam.py, orbit_block.py, beta_cover.py, blockopt(_fam).py, ub_split.py, hub_struct.py,
  fan_vs_beta.py, cegar_sph(2,3,_final).py, cegar4d(2).py, star*.py, qstar.py (+ older); data in out/, aws/.
ORCHESTRATOR (2026-12-02 18:42 UTC): agent ub owns the general, contact-free, rigorous UB machinery (explicit δ, r0 = 1/3, 3/8); open3b keeps the
  crux-row work and posts its large-E sets for ub: exact/README.md (11 exact rational sets, integer-verified diameter <= 1 in the ball;
  max E_est(0.999) 0.397, E_est(0.99999) 0.344 — contact star + adversary); no duplication of the general measure lemma —
  my contact-free FF test (blockopt_ball.py) is handed over, not continued.
PREDICTION P-FREE (2026-12-02 18:42 UTC, before runs): the CONTACT-FREE cell-targeting adversary (ubinc_free.py, 40,000 steps, from one point) at
  r = 1/3 reaches fresh E(0.999) <= 0.5; at r = 0.31 <= 0.1, at r = 0.32 <= 0.25.  STOP TRIGGER: E >= 0.8 at r = 1/3 => tell ub at once
  (threat to its contact-free M2), and isolate the structure.
Running (AWS): free_r0333_s91/s92, free_r031_s93, free_r032_s94 (P-FREE); capsym_M60/M72b/M72c, pirotblk_M72/M120 (P-CAPSYM), sph20v2 (spherical box-CEGAR).
