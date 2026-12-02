# cex4 — Theorem E: virtual-edge colouring of finite sets in ℝ⁴ (non-spherical edge-plane lemma)

Status: **proved** — fresh reviewer 2026-12-02 ≈02:20 UTC (statement and full proof inline): LEMMA 2′ NO GAPS, THEOREM E NO GAPS, OVERALL COMPLETE. Numerical checks: lemma2_adv.py, lemma2_2d.py (adversaries), thmE_test.py.

## Lemma 2′ (edge-plane projection, non-spherical)
Let c ∈ ℝ⁴, r ∈ (1/4, 1/2], p, q ∈ ℝ⁴ with |p − c|² = |q − c|² = r and |p − q| = 1; m = (p + q)/2;
W = span(p − c, q − c); π = orthogonal projection onto W^⊥. If x, y ∈ ℝ⁴ satisfy
  |x − c|² ≤ r, |y − c|² ≤ r;  |x − p|, |x − q|, |y − p|, |y − q| ≤ 1;  |x − m|, |y − m| ≥ 1/2;  |x − y| = 1,
then ⟨π(x − c), π(y − c)⟩ ≤ 0.

*Proof.* Put c = 0, h = |m| = √(r − 1/4) > 0, e₁ = q − p, e₂ = m/h (orthonormal basis of W). For a point x write
x = ξ₁e₁ + ξ₂e₂ + π_x and z = (ξ₁, ξ₂); so p = (−½, h), q = (½, h), m = (0, h).
1. |x|² = |z|² + |π_x|² and |x − s|² = |z − s|² + |π_x|² for s ∈ {p, q, m} (these lie in W). Expanding,
   1 − |z − p|² = 1 − r − |z|² − ξ₁ + 2hξ₂ and 1 − |z − q|² = 1 − r − |z|² + ξ₁ + 2hξ₂. Hence
   |π_x|² ≤ φ(z) − |z|²,  φ(z) := min(r, 1 − r + 2hξ₂ − |ξ₁|).
2. |x − m| ≥ ½ gives |π_x|² ≥ ¼ − |z − m|². Comparing with the three upper bounds of step 1, and using
   |z − m|² − |z|² = −2hξ₂ + h², |z − m|² − |z − p|² = −ξ₁ − ¼, |z − m|² − |z − q|² = ξ₁ − ¼:
   ξ₂ ≤ h and |ξ₁| ≤ ½. Likewise for y = (η₁, η₂, π_y): η₂ ≤ h, |η₁| ≤ ½.
3. 1 = |x − y|² = |z − w|² + |π_x|² + |π_y|² − 2⟨π_x, π_y⟩ (w = (η₁, η₂)), so by step 1
   2⟨π_x, π_y⟩ ≤ φ(z) + φ(w) − 2⟨z, w⟩ − 1 =: Φ − 1. It suffices to show Φ ≤ 1.
4. Put a = |ξ₁|, b = |η₁| ∈ [0, ½], u = 2hξ₂, v = 2hη₂ ≤ k := 2h² = 2r − ½ ∈ (0, ½], c₀ := ½ − k ≥ 0.
   Then 2⟨z, w⟩ = 2ξ₁η₁ + uv/k ≥ −2ab + uv/k, φ(z) = min(r, 1 − r + u − a), and φ(z) = r ⟺ u ≥ k − ½ + a.
   (i) φ(z) = φ(w) = r: (u, v) ∈ [a − c₀, k] × [b − c₀, k]; the bilinear uv is minimal at a corner, and
       k² ≥ k(2ab − c₀) (⟸ ab ≤ ¼), k(a − c₀) ≥ k(2ab − c₀) (⟸ a ≥ 2ab), likewise k(b − c₀), and
       (a − c₀)(b − c₀) − k(2ab − c₀) = (c₀/2)(1 − 2a)(1 − 2b) ≥ 0 (use 1 − 2k = 2c₀, c₀ + k = ½).
       So uv/k ≥ 2ab − c₀ and Φ ≤ 2r + 2ab − uv/k ≤ 2r + c₀ = 1.
   (ii) φ(z) = 1 − r + u − a, φ(w) = 1 − r + v − b: u′ = k − u ≥ ½ − a ≥ 0, v′ = k − v ≥ ½ − b ≥ 0,
       u + v − uv/k = k − u′v′/k, so Φ ≤ 3/2 − a − b + 2ab − u′v′/k = 1 + ½(1 − 2a)(1 − 2b) − u′v′/k
       ≤ 1 + (1 − 2a)(1 − 2b)(½ − 1/(4k)) ≤ 1 since k ≤ ½.
   (iii) φ(z) = r, φ(w) = 1 − r + v − b (u ≥ a − c₀, v ≤ b − c₀): Φ ≤ 1 + v(1 − u/k) − b(1 − 2a), and
       1 − u/k ≥ 0. If v ≤ 0 done. If v > 0: v(1 − u/k) ≤ (b − c₀)(½ − a)/k, and
       (b − c₀)(½ − a)/k ≤ 2b(½ − a) ⟺ (½ − a)(b − c₀ − 2bk) ≤ 0 ⟺ (½ − a)(k − ½)(1 − 2b) ≤ 0, true.
   (iv) symmetric to (iii). ∎
Remarks. (1) Both p and q must lie on the sphere: with p or q inside the ball the adversary (lemma2_adv.py) reaches
⟨π_x, π_y⟩ = r − ¼ > 0 (x, y on the sphere, x − y ∥ W). (2) With p, q on the sphere the adversary's maximum is 0 for
r ∈ [0.26, 0.40] (150 starts each), attained e.g. by triangles p, q, y. (3) This is the non-spherical form of agent
sph's Lemma 2 (edge-plane colouring); the open ball B(m, ½) plays the role of sph's cap B5 (on a sphere they coincide).

## Theorem E (virtual-edge colouring)
Let X ⊂ ℝ⁴ be finite with all pairwise distances ≤ 1, and G(X) its diameter graph (pairs at distance exactly 1).
Suppose there are c ∈ ℝ⁴, r ∈ (1/4, 1/2] and p, q ∈ S(c, √r) with |p − q| = 1 and q ∉ X such that, with
m = (p + q)/2 and B5 := X ∩ B°(m, ½) (open ball):
 (a) |x − p| ≤ 1 and |x − q| ≤ 1 for every x ∈ X;
 (b) |x − c|² ≤ r for every x ∈ X \ B5;
 (c) no point of X \ (B5 ∪ {p}) lies in the affine plane c + span(p − c, q − c).
Then χ(G(X)) ≤ 5.
*Proof.* Colour 5: B5 ∪ (X ∩ {p}). It is independent: points of B5 are pairwise < 1 apart, and if p ∈ X and y ∈ B5
then |y − p| = 1 would give |y − q|² = 2|y − m|² + ½ − |y − p|² < 0. Every other x ∈ X has π(x − c) ≠ 0 by (c);
give it the index k ∈ {1, 2, 3, 4} of the half-open quarter of the plane W^⊥ containing the direction of π(x − c)
(quarters [kπ/2, (k+1)π/2) for a fixed origin of angles). Adjacent x, y of this kind satisfy the hypotheses of
Lemma 2′ ((a), (b), x, y ∉ B°(m, ½)), so ⟨π(x − c), π(y − c)⟩ ≤ 0: their directions differ by ≥ 90°, while two
nonzero vectors in one half-open quarter make an angle < 90°. ∎

## Reading
- A finite counterexample (χ ≥ 6) admits no such virtual edge (p, q; c): for every ball B(c, R) with R² ∈ (¼, ½] and
  every pair p, q on its boundary at distance 1 within distance 1 of all of X, some point of X outside B°(m, ½) lies
  outside B(c, R) or on the plane (degenerate), or q ∈ X.
- p may be a real point of X (it joins colour 5). With p, q both real, sph's extra condition on q is needed.
- Numerical (thmE_test.py): a virtual edge exists and the colouring is proper on sph's adversarial spherical sets at
  116°, 118°, 122°, 126° (120 points each), on a 10-point strongly self-dual set (ssd_4_10_1, r = 0.359), and on a 7-point
  crux configuration; none found (penalty ≈ 5·10⁻¹², i.e. only degenerate/real edges) on the 10-point set with minimum
  degree 5 at θ = 108° (ssd_4_10_10, r = 0.382): "tight" sets, where every candidate edge is blocked, are the residue.

## Corollary E1 (finite free contact neighbourhoods)
Let X ⊂ ℝ⁴ be finite with all pairwise distances ≤ 1 and χ(G(X)) ≥ 6. Let B(o, √r) be a closed ball containing X with
r ∈ (¼, ½], and let p ∈ X with |p − o|² = r such that no other point of X lies on the line through o and p. Then
  F_p := {q ∈ ℝ⁴ : |q − o|² = r, |q − p| = 1, |q − x| ≤ 1 for all x ∈ X}
is a finite set.
*Proof.* Suppose F_p is infinite; then F_p \ X is infinite. For q ∈ F_p, the vectors p − o and q − o are linearly
independent: both have length √r, q ≠ p, and q = 2o − p would give |q − p| = 2√r > 1. Call q bad if some
x ∈ X \ {p} lies in the plane o + span(p − o, q − o). For such x, x − o and p − o are independent (x is not on the line
op), so span(p − o, q − o) = span(p − o, x − o) =: W_x and q ∈ o + W_x. In the 2-plane o + W_x the circles
|q − o| = √r and |q − p| = 1 (distinct centres) meet in at most two points; so each x gives at most two bad q, and
there are finitely many bad q. Pick q ∈ F_p \ X not bad. Theorem E applies with c = o: |p − q| = 1, p, q ∈ S(o, √r),
q ∉ X; (a) |x − p| ≤ 1 (pairwise distances ≤ 1, p ∈ X) and |x − q| ≤ 1 (q ∈ F_p); (b) X ⊂ B(o, √r); (c) q is not bad.
So χ(G(X)) ≤ 5, a contradiction. ∎
*Remarks.* (1) Every neighbour of p on the sphere S(o, √r) lies in F_p, so F_p ⊇ N(p) ∩ S(o, √r); the corollary says the
region of the 2-sphere Σ_p = S(o, √r) ∩ S(p, 1) left free by the balls B(x, 1) has no interior and no arcs: all its points are
isolated. (2) Each B(x, 1) ∩ Σ_p is a closed cap of Σ_p containing at least a closed hemisphere of Σ_p when |x − o|² ≤ r (the
centre of Σ_p is o − ((½ − r)/r)(p − o) and ⟨x − o, p − o⟩ ≤ r), so the complementary open caps are at most open hemispheres
and the points of X must cover Σ_p up to finitely many points with such caps. (3) The line hypothesis excludes only points x = o + λ(p − o), x ≠ p. Such an x lies in every plane through o and p, so it
breaks Theorem E's condition (c) for every q unless x ∈ B°(m, ½) (e.g. x = (o + p)/2 has |x − m|² = r/4 < ¼ and joins colour 5).
Open note: a counterexample with χ ≥ 6 is "totally tight": no configuration (c, r, p, q) satisfying all hypotheses of Theorem E.
Status: **proved** — fresh reviewer 2026-12-02 ≈03:38 UTC: COROLLARY E1 NO GAPS; Remarks (1), (2) correct; Remark (3) corrected
as above (collinear points inside B°(m, ½) are harmless).
