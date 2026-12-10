# UB.md — the union-bound lemma for central fans at the type-3 crux (agent a research track)

Labels: PROVED / NUMERICAL.  Notation: c3b.py; Q Haar-random in O(4); central fan cells C_k(Q) = {x : <x, Q v_k> >= <x, Q v_j> ∀j}.

## Statement
**Lemma UB(T) (conjecture).** For every COMPACT admissible crux set X at r = 1/3 (compactness makes each bad-cell event a
closed subset of O(4), so the count is measurable),
  E_Q[ #{k : the closed cell C_k(Q) contains x, y ∈ X with |x − y| >= T} ] < 1.
By symmetry the expectation equals 5·P_Q(C_0(Q) contains such a pair): ONE random cone must capture a far pair with probability < 1/5.

**UB(T) ⇒ compact crux at r = 1/3 (PROVED, one line).** For compact admissible X the expectation < 1 gives P_Q(no bad cell) > 0, so
some fan has no closed cell containing two points of X at distance >= T; the closed-cell traces (compact) have diameter < T and cover
X (ties to the least incident index: at most five parts).  No compactness principle and no finite family are needed; the good
fans form a set of measure >= 1 − E.  The count is monotone in X, so it suffices to treat inclusion-maximal admissible sets.
Reviewer (fresh, 2026-12-02 15:50 UTC): implication and the symmetry identity E = 5·P(C_0 bad) valid (right multiplication by a
simplex symmetry taking v_0 to v_k preserves Haar measure); wording repaired below.

**Margin-free form (PROVED, compactness).** UB(1) — exact diametral pairs only — already gives the compact crux (parts of diameter
< 1).  Conversely UB(1) for every compact X implies UB(T_0) for some T_0 < 1: E_T(X) is upper semicontinuous in X (Hausdorff limits
of bad pairs stay bad, cells are closed) and decreases to E_1(X) as T ↑ 1 (a fan bad at every T < 1 has, by compactness, a pair at
distance 1 in one closed cell); Dini's argument on the Blaschke-compact space of compact admissible sets gives one T_0 with
E_{T_0} < 1 everywhere.  So UB(1) is the cleanest target.

## Numbers
- Cell angle (PROVED, reviewer's proof): two unit vectors u = As, v = At of one cell (A = the four unit generators, s, t >= 0) satisfy
  u·v >= −2/3: A^T A = (5I − J)/4 has singular values 1/2 and sqrt5/2, and ||s − t|| <= ||s + t|| for s, t >= 0, so
  ||u − v|| <= sqrt5 ||u + v||, i.e. 2 − 2c <= 5(2 + 2c).  Equality at opposite edge midpoints (131.81 deg).
- Shell (cex4; PROVED from the cell angle): a same-cell pair at distance >= T has both radii >= rho(T) = sqrt(T^2 − 5R^2/9) − 2R/3,
  since T^2 <= a^2 + R^2 + (4/3)aR = (a + 2R/3)^2 + 5R^2/9 (values rounded: 0.5067 at T = 0.99, 0.5167 at 0.999, 0.5178 at 1).
- Single pair (NUMERICAL estimates, 400,000 samples per angle): probability that two directions at angle g lie in one cell of a
  random fan: p(90) 0.141, p(100) 0.079, p(110) 0.030, p(115) 0.0134, p(120) 0.0033, p(125) 0.00017, p(130): no hit observed.  So a
  diametral pair on the circumsphere (120 deg) blocks a random fan with estimated probability 0.33 %; interior diametral pairs
  subtend larger angles (and are estimated to block less).
- E[#bad cells] (rot_measure.py, 3,000-4,000 Haar rotations):

| set | T = 0.97 | T = 0.99 | T = 0.999 |
|---|---|---|---|
| cex4 T* set tstar_r333 (46 pts) | 0.29 | 0.13 | 0.09 |
| cex4 dcegar stalls (721 / 548 pts) | 0.78 / 0.65 | 0.34 / 0.26 | 0.23 / 0.19 |
| cex4 greedy completion cb_s2 (2,000-pt sample) | 0.28 | 0.11 | 0.09 |
| spherical greedy completions (611-2,003 pts) | 0.91 | 0.37-0.43 | 0.11-0.15 |
| measure adversary madv (615 pts) | 1.06 | 0.41 | 0.12 |
| NLP rotation-blocking adversary incblock T = 0.99 / 0.999 | 1.16 / 0.95 | 0.58 / 0.41 | 0.30 / 0.24 |
| NLP cell-targeting adversary ubinc T = 0.999 (168 pts) | — | — | 0.18 (fresh sample) |
| open3's Lemma X counterexample (435 pts) | 0.05 | 0.05 | 0.04 |

  Sample estimates: above 1 at T = 0.97 on several sets, up to 0.67-0.76 at 0.99 (ubinc T = 0.99 run, still rising), and at most
  0.35 (training sample; 0.28 fresh) at T = 0.999 on every set built so far — an observed factor of about 3 below the UB threshold.
- Rest of Open3 (cex4's hardest sets, fan centred at the circumcentre, R = sqrt r): r = 0.30 equilateral/isosceles E = 0.000 at
  T >= 0.97 (cells of the r = 0.3 ball have diameter exactly 1); r = 0.32 isosceles E <= 0.10 (0.97), <= 0.03 (0.99), <= 0.02
  (0.999).  Among the tested sets UB is hardest at r = 1/3.
- Contrast: cex4 blocked sampled random families of 12-16 rotations (verified blocks), i.e. bad-rotation sets can contain such
  families, while no adversary made them LARGE at T = 0.999 (observed P_good >= 0.75 on fresh samples for every set built).

## What a proof needs
Bound, for ONE fixed cell C_0, the measure of ∪ over the near-diametral shell pairs (x, y) of X of {Q : Q^{-1}x, Q^{-1}y ∈ C_0}
below 1/5 (this proves UB; bounding the union over all cells below 1 would only give a good fan, not UB).  Each pair contributes
p(angle)/5 (estimated <= 0.0037/5 at T = 0.999); a proof must control the overlap of these sets, i.e. how many 'independent' near-diametral shell pairs a set of
diameter 1 in B(0, 1/sqrt3) through the three contacts can have.  A crude Lipschitz covering (support map of a constant-width body
is 1-Lipschitz) loses a factor ~20; correlations of nearby pairs must be used.

## Contact stars — an explicit near-extremal structure (NUMERICAL, star.py, star_split.py)
Sigma_k = {x on the circumsphere : |x − p_k| = 1, x ∈ Omega_3} (a on the edge [p_l, p_m], b on the circle |b|^2 = R^2 − |a|^2) is a
2-sphere of radius 1/2, so it has diameter exactly 1 and X_k = {p_0, p_1, p_2} ∪ Sigma_k is admissible (1,500-point samples: exact
check passes).  E[#bad cells] for X_0 (2,000 rotations): T = 0.99: 0.63 (0.19 from the pairs (p_0, y), 0.44 inside Sigma_0);
T = 0.999: 0.37 (0.19 + 0.18); T = 1: 0.19 from p_0's pairs on random samples, but with EXACT antipodes in the sample
(star_E1.py, 2026-12-02 19:00 UTC) the continuum value is E_1(X_0) ≈ 0.40 = 0.2025 (pairs (p_0, y)) + ≈ 0.20 (antipodal pairs (y, −p_0 − y) of Σ_0;
0.140 / 0.169 / 0.185 / 0.192 at 500 / 2,000 / 8,000 / 32,000 sample points), nearly disjoint events.  This single explicit set beats every adversarial set built
(fresh 0.28–0.38 at 0.999).  Two full stars are incompatible (Sigma_0 ∪ Sigma_1 is not admissible; greedily only 6 points of Sigma_1, Sigma_2
fit next to Sigma_0).  Reading: the capture probability of one full star (≈ 0.19 at T = 1) is the natural unit; UB(1) asks that X
cannot hold the equivalent of 5 independent full stars.
The star constant is a property of ONE cell (qstar.py, 600,000 samples; projection of −d onto the cell cone by NNLS, generators when
−d is polar): q*(θ) = P(the cell of a uniform random direction d contains a direction at angle >= θ from d) = 0.557 (110°),
0.393 (115°), 0.2106 ± 0.0005 (119.8°), 0.2025 ± 0.0005 (120°), 0.163 (121°), 0.037 (125°), 0.0008 (130°).  A contact whose whole
120°-sphere lies in X makes its own cell bad with probability q*(120°) ≈ 0.2025 (matches the star estimate 0.19 ± 0.01).
Partial stars at all three contacts (multistar.py: b-angle sectors of Sigma_0, Sigma_1, Sigma_2, pruned to admissibility) give
only E = 0.08–0.22 (T = 0.999) — less than one full star.

## Proof architecture suggested by the geometry (HEURISTIC)
Inside one cone C_0 ∩ B(0, R) a pair at distance >= T ≈ 1 has both endpoints near the circumsphere (shell above), at polar angles
from the cone axis summing to 120-131.8 deg, with antipodal tangent directions along one of the 3 octahedral axes (opposite-edge
midpoints, 65.9 + 65.9 deg) or the 4 tetrahedral directions (vertex 75.5 deg / opposite face centre 52.2 deg).  So a random cone can
capture a far pair (x, y) of X only if (a) its axis lies within some ψ(T) of the pair's angular bisector and (b) its rotation about
the axis aligns the pair's tangent direction with one of 14 allowed directions within some α(T).  ψ(T), α(T) depend on ONE cone and
ONE pair (finite-dimensional, computable with margins).  UB then reduces to a statement about X alone: the ψ-neighbourhood of the set
of bisectors of X's far shell pairs, weighted by the alignment probability, has measure < 1/5.  For sets whose far-pair bisectors form
a surface of bounded area this is small; the difficulty is X with a 3-parameter family of far shell pairs (complete bodies hugging the
circumsphere), where the bisector set can be 3-dimensional.

## Regular chords versus stars (HEURISTIC, with one exact step)
For a body K of constant width 1 the diametral chords are [x(u), x(u) − u], u ∈ S³.  By Fubini, E_Q[ 3-measure of {u : chord_u lies in
one cell of Q} ] = ∫ P_Q(chord_u in one cell) du <= vol(S³)·p(120°) ≈ 19.74 × 0.0033 ≈ 0.065 (exact identity; the numerical input is p).
So chords that are captured in 'fat' families (smooth boundary) are rarely captured; Markov's inequality would finish if every
captured chord came with a captured family of measure >= η > 0.07.  The obstruction is exactly the singular points: a star
(p_0 with its 2-dimensional partner sphere) has chord directions of measure 0 yet is captured with probability 0.2025.  By the crux's
Theorem SR only the singular closure V̄ of K needs to be split, so the relevant statement is UB for V̄ — whose extremal structures are
stars.  A proof could therefore combine (i) a count/measure of the stars of V̄ weighted by their partner spheres (each full star
<= q*(120°) ≈ 0.2025) with (ii) the Fubini bound for any regular parts.  Finite V̄: a random fan fails with probability at most
Σ over diametral pairs of p(angle) (≈ 0.0033 per circumsphere pair, far less for interior pairs), so finite singular sets with
weighted pair count below 1 are 5-coloured by some fan (margin-free, enough for Theorem FS).

## Decomposition by pair type (NUMERICAL, ub_split.py, T = 0.999, 2,000 rotations; union E vs. the three parts)
| set | E | pairs with a contact | both on the circumsphere | an interior endpoint |
|---|---|---|---|---|
| ubinc s11 (549 pts, 52 % on the sphere) | 0.338 | 0.127 | 0.146 | 0.330 |
| ubinc_r r = 1/3 (740 pts) | 0.309 | 0.107 | 0.147 | 0.302 |
| ubinc_r T = 0.99999 (551 pts) | 0.281 | 0.088 | 0.067 | 0.229 |
| contact star X_0 (1,503 pts) | 0.378 | 0.206 | 0.178 | 0 |
| dcegar 0.97 (721 pts) | 0.215 | 0.123 | 0.064 | 0.072 |
All three types matter; for adversarial sets the pairs with an interior endpoint (both radii >= 0.5178, central angle 120-131.8°,
individual capture probability <= p(125°) ≈ 1.7e-4 already at radii (R, 0.55)) carry most of E, by sheer number (a 3-parameter
family on the part of the boundary of a completion that runs just inside the circumsphere).  cex4's structural remark (PAIR.md 16:4x):
points in the relative interior of K ∩ S(0, R) have the single normal x̂ and the partner x − x̂ at central angle 180°, so on the
circumsphere only RIM points and corners (stars) give capturable pairs.

## Symmetric fans (sym_fan.py, ubinc_sym.py, blockopt_fam.py, orbit_block.py; 2026-12-02 17:38 UTC)
Frames whose 3-cycle (v0 v1 v2) is the contact rotation: v_i = (sqrt(5/6) a_i, c) (i <= 2), v3, v4 in Pi with v3 + v4 = −3c,
|c| = 1/sqrt6; parameters alpha (rotation of the a_i in W) and beta (direction of c in Pi).  Cell rule: W-height
s(w) = sqrt(5/6) max_i <w, a_i> against Pi-height h(b) = max(<b, g3>, <b, g4>) (g_j = v_j − c, |g_j| = sqrt(5/3), ±37.76° from −c):
s >= h -> the W sector of the winning a_i, else the Pi class of the winning g_j ('3 contact + 2 Pi-sector').
- NUMERICAL: best symmetric fan = t(X) on the DRAT-certified T* sets (0.9028 tstar_r333, 0.9036 cb_r333_f).
- PROVED (one line each): for alpha = 0 the W cell C_k satisfies <w, p̂_k> >= <w, p̂_l> for all l, and summing over l (Σ p̂_l = 0)
  gives <x, p̂_k> >= 0: C_k lies within 90° of p_k, so |p_k − y|^2 <= 2R^2 = 2/3 for y ∈ C_k, and p_k lies in no other cell — contact
  pairs are never captured.  A nonzero x in a Pi cell C_j has <x, v_j> > 0 (Σ_i <x, v_i> = 0), so a Pi cell never holds two points
  whose Pi parts are opposite multiples of one vector.
- NUMERICAL: each fixed symmetric fan meets Omega_3 in cells of diameter 1.054 (W) and 1.041 (Pi) (sym_diam.py); a Pi-rotation
  invariant admissible set puts at most 0.9900 into one cell (orbit_block.py).
- **Negative (P-SYMBLK failed, stop trigger fired):** FINITE subfamilies of the 1-parameter family alpha = 0 (Pi rotations) are
  blocked: blockopt_fam finds verified blocking configurations for 3, 4, 6, 8, 12, 16 and 24 equally spaced beta at T = 0.999 in the first start (24 fans: 48
  points + contacts, float-verified: diameter 1.0000000000000002, all 24 fans have a far pair in one closed cell), almost all in
  the W cell of p_0: three 'Pi-pole' clusters (w ≈ 0, |b| ≈ 0.55, Pi-angles ≈ 120° apart) with partners (w ≈ 0.45 â_0, b ≈ 0.35
  opposite).  The cell-targeting adversary reaches fresh E = 0.52 (T = 0.999, 197 points) and **1.09** (T = 0.99999, 99 points,
  P_good 0.22) on this family.  The 2-parameter family behaves like Haar fans (fresh E 0.30, P_good 0.72 at T = 0.999, 355 points).
  The CONTINUUM family is not shown blocked: the 24-fan blocking set covers 75 % of the beta-circle, the T 0.99999 adversary set 77 %
  (beta_cover.py, closed cells, 36,000-point grid).  Lesson so far: finite subfamilies of low-dimensional families are cheap to block
  (Pi-pole stars).  PREDICTION P-PIROT (2026-12-02 18:05 UTC, before runs): blockopt blocks 72 equally spaced members (5°) at T 0.999 within 50
  starts and the set covers >= 95 % of the circle; a good-frame-targeting adversary covers 100 %.  STOP TRIGGER: 72 members not
  blocked in 50 starts => the continuum Pi-rotation family may be unblockable: a 1-dimensional proof target (Lemma SYM).
  OUTCOME (2026-12-02 18:57 UTC): a good-frame-targeting adversary started from the 36- and 48-member blocking sets covers 98.9 % / 96.2 % of the
  continuum beta-circle (beta_cover.py, closed cells; 115 / 134 points, E 1.23-1.27): the continuum family is effectively blockable;
  Lemma SYM dropped.  Finite members: 36 and 48 blocked; 60 and 72 undecided after 1-2 NLP starts (runs stopped).
