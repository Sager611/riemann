# ROW.md — central fans on the whole a research track row 0.3 <= r <= 1/3 (agent a research track; review 2026-12-02_1617 START 1)

Labels: PROVED / NUMERICAL.  Setting: X compact, diam X <= 1, minimal ball B(0, sqrt r) (any three-contact triangle, or none);
central fans F_Q (closed cells C_k(Q), apex at the circumcentre 0, Q Haar in O(4)); for T <= 1,
  B_T(X) = {Q : some closed cell of F_Q contains x, y ∈ X with |x − y| >= T},   E_T(X) = Σ_k P_Q(cell k of F_Q is bad) = 5 μ(B_T^0(X)).
E_T(X) < 1 ⇒ some fan has no bad cell ⇒ X splits into five parts of diameter < T (UB.md).

## 1. Facts used (PROVED; fresh reviewer 2026-12-02 16:28 UTC: F1-F4, §3 and the splitting step pass; Theorem E repaired below)
(F1) Cell angle: two points of one closed cell span an angle <= arccos(−2/3) = 131.81°, with equality exactly for the normalised
     opposite edge midpoints (w_a + w_b, w_c + w_d) of that cell (equality case of ||A(s−t)|| <= σ_max||s−t||, ||A(s+t)|| >= σ_min||s+t||:
     s+t ∥ (1,1,1,1) and s−t ⊥ (1,1,1,1) with disjoint supports force s ∝ (1,1,0,0), t ∝ (0,0,1,1) up to order).
(F2) Same-cell pairs: |x − y|^2 <= |x|^2 + |y|^2 + (4/3)|x||y| <= (10/3) r, equality iff |x| = |y| = sqrt r and (F1) is tight.
(F3) Monotone limits: B_T(X) is closed, decreases as T increases, and ∩_{T<1} B_T(X) = B_1(X) (compactness of X² and closed cells);
     so E_T(X) ↓ E_1(X).  Upper semicontinuity: if (r_n, X_n) → (r, X) (Hausdorff) then limsup B_T(X_n) ⊂ B_T(X), hence
     limsup E_T(X_n) <= E_T(X).
(F4) Diametral pairs: if K ⊇ X is a completion of constant width 1, every pair x, y ∈ X with |x − y| = 1 is (x(u), x(u) − u) for the
     unique support point x(u) of K in direction u (opposite support points differ by u: their projection distance is 1 and their
     distance <= 1); u ↦ x(u) is 1-Lipschitz (d = x(u) − x(v): |d − u|, |d + v| <= 1 give |d|^2 <= d·(u − v)).  Hence the set D(X)
     of diametral pairs of X is a Lipschitz image of a subset of S³: Hausdorff dimension <= 3.

## 2. Theorem E (lower end of the row) — PROVED
At r = 0.3 every compact X of diameter <= 1 in B(0, sqrt 0.3) has E_1(X) = 0.  Consequently there are δ > 0 and T_0 < 1 such that every
compact admissible set with 0.3 <= r <= 0.3 + δ (any contact triangle) splits into five parts of diameter < T_0.  (Below 0.3 the fixed
fan gives diameter <= sqrt(10r/3) < 1 for each r, but NOT uniformly as r ↑ 0.3 — reviewer's example: directions near two opposite edge
midpoints of one cell plus the direction −(p+q)/|p+q| at radius sqrt r; a uniform margin on [r_1, 0.3 + δ] follows by running the
slice argument in a parameter space that extends below 0.3 and taking the larger of the two thresholds.)
*Proof.* By (F2) with (10/3)·0.3 = 1, a pair at distance 1 inside a closed cell has both points on the sphere |x| = sqrt 0.3 at an
exact opposite-edge-midpoint position of that cell (F1).  For a fixed diametral pair at angle 131.81° and a fixed one of the 15·2
ordered midpoint pairs, the rotations realising it form a coset of the stabiliser O(2) (dimension 1).  The orbit map of O(4) onto
ordered pairs at the fixed radius and angle has smooth local sections with fibre O(2); in relatively compact charts the lifts are
Lipschitz, so B_1(X) is covered by countably many Lipschitz images of (subsets of D(X)) × O(2) — Hausdorff dimension <= 3 + 1 = 4 < 6
(F4) — and has Haar measure 0: E_1(X) = 0.
For each such X, (F3) gives T_X < 1 with E_{T_X}(X) < 1 and, by upper semicontinuity, an open neighbourhood N_X of (0.3, X) in the
compact space Z = {(r, X) : 0.3 <= r <= 1/3, X compact admissible at r} on which E_{T_X} < 1.  Finitely many N_X cover the compact
slice {r = 0.3}; put T_0 = max T_X.  The union of the N_X is an open neighbourhood of the slice in the compact Z, so it contains
{r <= 0.3 + δ} for some δ > 0 (tube lemma); there E_{T_0} <= E_{T_X} < 1. ∎
(The constants are not explicit.  An explicit δ needs a quantitative version: for r < 0.3102 capturable diametral pairs lie within an
explicit ε(r) of the rigid midpoint pairs, giving E_1 <= C ε(r)^2 via a covering of D(X) by O(ε^{-3}) balls.)

## 3. Row reduction (PROVED) — the 'transport' from r = 1/3 to the row
If E_1(X) < 1 for every compact admissible X at every r ∈ [0.3, 1/3] (lemma UB(1) on the whole row), then there is ONE T_0 < 1 such that
every compact admissible set of the row splits into five parts of diameter < T_0 (Open3 with a uniform margin).
*Proof.* The argument of §2 verbatim on all of Z instead of the slice r = 0.3. ∎
We have no transport lemma in r (we know no map between admissible sets at different r that preserves both admissibility and
same-cell far pairs), so the row is handled by stating UB(1) for all (r, triangle) at once (at r = 1/3 the only three-contact
triangle is the equilateral one: 0 in the triangle and sides <= 1 = chords of 120° force it); §2 settles a neighbourhood of r = 0.3, and the numerics below locate the
difficulty at r = 1/3.

## 4. Numbers along the row (NUMERICAL, rot_measure.py; cex4's hardest sets at each r)
| r | sets | E at T = 0.97 | 0.99 | 0.999 |
|---|---|---|---|---|
| 0.30 equilateral / isosceles | cb_r030eq_a, cb_r030iso_a | 0.000 | 0.000 | 0.000 |
| 0.32 isosceles | cb_r032iso_a / _c | 0.095 / 0.104 | 0.004 / 0.030 | 0.001 / 0.020 |
| 1/3 equilateral | contact star; adversarial sets (UB.md) | > 1 | 0.6-0.85 | 0.28-0.38 (T = 1: contact star 0.19) |

Row scan with the cell-targeting adversary (ubinc_r.py: NLP placement of far pairs into not-yet-bad (rotation, cell) slots, 40,000
steps, training rotations resampled every 3,000 steps; FRESH 4,000-rotation estimate of E at T = 0.999; contacts of cex4's hardest sets
or equilateral):
| r | 0.30 eq / iso | 0.31 eq | 0.32 eq / iso | 0.325 eq | 0.33 eq | 1/3 eq |
|---|---|---|---|---|---|---|
| E (fresh) | 0.000 / 0.000 | 0.006 | 0.068 / 0.082 | 0.141 | 0.253 | 0.309 |
| points | 65 / 47 | 241 | 477 / 591 | 639 | 681 | 740 |
At r = 1/3 with T = 0.99999 (practically UB(1)): fresh 0.261 / 0.237 (two seeds, 551 / 518 points); contact star 0.2025 (exact constant
q*(120°)).  So along the whole row the adversary stays below 0.31, increasing monotonically with r; r = 0.3 is 0 as Theorem E predicts.
Capturable diametral pairs need angle >= γ_min(r) = arccos((2r − 1)/(2r)): 131.8° (0.30), 127.8° (0.31), 124.0° (0.32), 120° (1/3);
a single pair is captured with probability p(γ) (UB.md: 0.0033 at 120°, 0.00017 at 125°, 0 observed at 130°).

## 5. What remains for Open3 through fans
UB(1) for r ∈ (0.3 + δ, 1/3]: an overlap ('star capacity') lemma for the diametral pairs of admissible sets (UB.md), uniform in the
triangle.  Exact obstruction route: a compact admissible X with B_1(X) = O(4) up to measure zero would refute UB(1) at its r; no
construction reaches E_1 > 0.4 (r = 1/3) and E_1 = 0 is proved at r = 0.3.
