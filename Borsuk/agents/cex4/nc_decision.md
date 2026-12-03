# Decision (review 0012 START 1): an exact blocker for NC(β) at the crux — cex4 report (2026-12-03 00:46 UTC)

**Answer: YES.** C15* (open3b BARRIERS.md; NORMAL.md N9) is an exact admissible crux set at r = 1/3 such that every crux body K ⊇ C15*
has, for every β, a normal cone fitting no O_k(β) of NC(β); more strongly, no cover whose contact colours contain open caps of radius
> 60° fits K (Lemma CAP60). Decision changed: the contact-anchored normal covers (NC(β), every anchored frame α, any cap > 60°) are closed
as a route to Open3, because the crux point r = 1/3 belongs to the row.

## Verification (cex4, independent of open3b's code)
- Exact data (c15_exact_check.py, sympy over Q(√3), built from the definition): contacts p_k = R p̂_k, poles y_i = R b̂_i, crowns
  c_ik = y_i − u_ik, u_ik = −p̂_k/2 + (√3/2) b̂_i; all 15 points on S(0, 1/√3); all pairwise distances ≤ 1 with exactly 33 unit pairs
  (3 contact, 3 pole–pole, 9 pole–crown, 18 crown–crown); Σ p_k = 0; ⟨−u_ik, p̂_k⟩ = 1/2. Same distance multiset as sets/C15star.npy.
- Lemma CAP60 + the existence of crux bodies ⊇ C15* (completion of C15* ∪ B̄(0, 1 − R) lies in B̄(0, R)): fresh reviewer, NO GAPS.
- β-dependent depth (c15_variants.py, nc_scan.py; own frame and cone-projection code): min over β of max_i depth = 2.14° on a 0.5°/1°
  grid (open3b: 2.04° on 0.1°), every β blocked; without the pole–pole normals only 58.8 % of β (min depth −20.9°).

## Stability across the row (NUMERICAL unless marked)
- PROVED (elementary): for r < 1/3 no three points of an admissible set are pairwise at distance 1 (an equilateral triangle of side 1
  needs a ball of radius 1/√3), so CAP60's pigeonhole has no analogue below 1/3 (open3b reached the same conclusion).
- Odd cycles (odd_cap.py): star polygons of mutually diametral poles with crowns force the poles out of the contact colours only if those
  colours hold caps > t, t = 68.24° (pentagram; the same at r = 0.30–1/3) or ≈ 73° (heptagram) — above NC's 65.9°. The CAP-optimal
  pentagrams block no β of NC(β) (nc_scan.py: max depth −2.33°). open3b: pole blockers cover 83–93 % of β at r = 0.32–0.33.
- So the obstruction is an endpoint phenomenon; it does not change the decision (the row contains r = 1/3).

## What a new rule must do (for open3b)
In any fitting cover of a C15*-body the three poles take three distinct colours, and the colour of pole i must contain u_i1, u_i2, u_i3
(so it avoids −u_ik, which lie at exactly 60° from p̂_k), while each crown c_ik avoids the colour of pole i. Forced-cell conflict graph of
C15* = its diameter graph, χ = 3 (normal_conflict.py): C15*-bodies are not obstructed for ALL covers.

## Lesson
My random-candidate SAT/MaxSAT runs (P-NC, P-NCMAX) reported 'no blocker, ≤ 36 % of β' — they could not contain the 3-fold symmetric
measure-zero C15*. Structured candidates (symmetric pole triples / cycles with crowns) must enter every adversarial pool.

## Stability across the row — final (2026-12-03 02:26 UTC; details nc_below.md)
- CERTIFIED (exact Q(√3) admissibility + interval coverage of every β; checker reviewed NO GAPS): 21-point blockers of NC(β) at
  r = 0.3332672 and r = 0.3325821 (out/ncb33327.json, out/ncb_03326.json). With C15* at 1/3 (PROVED): exact blockers at three points of [0.3325, 1/3].
- NUMERICAL: symmetric family on a 0.5° grid blocks down to r₀ ≈ 0.332 (depth −0.0005° at 0.332, −0.18° at 0.3315); asymmetric
  families with 27–36 parameters gain ≤ 0.06° at r = 0.320–0.330 (P-STAB2). Earlier 2°-grid values were optimistic by 0.6–0.8°.
- Why the layer is thin: the blocker needs pole normals ≈ 30° from b̂_i in Π (the pole–pole directions at 1/3); below 1/3 a pole's
  normal cone lies in its lens cap of radius arccos(1/(2√r)) < 30°, and no three admissible points are pairwise at distance 1.
- Scope check: NC_ε with ε > ε* is not a rule — simplex cells have angular diameter arccos(−2/3) = 131.81°, so N°_ε(T_k) is
  antipodal-free iff ε ≤ ε* = (180° − 131.81°)/2; open3b's N10 covers every ε ≤ ε*, CAP60 every cap > 60°.
