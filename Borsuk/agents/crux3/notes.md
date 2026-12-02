# crux3 notes — Mid4 (r ∈ [3/10, 3/8])

Labels: proved / certified / numerical. Notation: K compact, diam K = 1, K ⊂ B(c, R), r = R², c = 0 unless stated.
Diametral pair = (x, y) ∈ K², |x − y| = 1; v = x − y, m = (x + y)/2 (so x = m + v/2, y = m − v/2).

## 0. Scope warning: Theorem E is a finite-set tool (proved)
- Mid4 is about compact K. Finite ⇏ compact in general: S² ⊂ ℝ³ — every finite subset has a matching as diameter graph (χ ≤ 2),
  yet S² needs 4 parts of smaller diameter. So "χ(G(X)) ≤ 5 for all finite X in the band" does NOT give Mid4.
- For complete (constant-width) K: ⋂_{x∈K} B(x,1) = K, so D(K) := S(c,R) ∩ ⋂_{x∈K} B(x,1) = K ∩ S(c,R): there are no virtual
  points; Theorem E (needs q ∉ X) never applies to complete bodies, and every K lies in a complete body of diameter 1.
  ⇒ Theorem E / tightness constrain finite counterexamples only; a Mid4 proof needs closed parts with margin on complete bodies.

## 1. Lemma DP (diametral pairs are 1-Lipschitz in their direction) — proved
For diametral pairs (x,y), (x',y') of a set of diameter ≤ 1 with directions v, v' and midpoints m, m':
  |x − x'| ≤ |v − v'|,  |y − y'| ≤ |v − v'|,  |m − m'| ≤ |v − v'|/2;  applying it to (y,x) (direction −v, same m):
  |m − m'|² ≤ (1 − |⟨v, v'⟩|)/2.
Proof. d := x' − x. |x' − y| ≤ 1 = |v|: |d + v|² ≤ |v|² ⇒ |d|² + 2⟨d,v⟩ ≤ 0. |x − y'| ≤ 1: |−d + v'|² ≤ 1 ⇒ |d|² − 2⟨d,v'⟩ ≤ 0.
Add: |d|² ≤ ⟨d, v' − v⟩, i.e. |d − (v'−v)/2| ≤ |v' − v|/2. Then |d| ≤ |v'−v|, and m' − m = d − (v'−v)/2. y likewise. ∎
So each direction carries at most one diametral pair; the pairs form the graph of a 1/2-Lipschitz midpoint map over a closed
set V(K) ⊂ S³ (3-dimensional), even in v ↦ −v.

## 2. Lemma A (apex lemma) — proved (from the Lean cone inequality)
Regular simplex fan, apex a, any rotation: x, y in one closed cone ⇒ |x − y|² ≤ (5/3)(|x−a|² + |y−a|²).
Identity: 5|x+y−2a|² − |x−y|² = 6[(5/3)(|x−a|²+|y−a|²) − |x−y|²] (a = 0: both sides = 12⟨x,y⟩ + 4(|x|²+|y|²)).
Hence a diametral pair in one closed cone has |m − a|² ≥ 1/20.
**Corollary A.** If every diametral midpoint of K lies in the open ball B°(a, 1/√20), the five closed cones at apex a
(any rotation) split K (compact parts without unit pairs ⇒ diameter < 1).
Since x, y ∈ B(c,R) gives |m − c|² + 1/4 ± ⟨m − c, v⟩ ≤ r, i.e. |m − c|² ≤ r − 1/4 − |⟨m − c, v⟩|, a = c recovers r < 3/10.
New regime: μ(K) := circumradius of the diametral-midpoint set M(K) < 1/√20 ⇒ splits, for every r.
Refinement A′ (exact cone condition): with w_j = (u_i − u_j)/|u_i − u_j| (j ≠ i; Gram (I+J)/2), m ± v/2 ∈ C_i(a)
⟺ ⟨m − a, w_j⟩ ≥ |⟨v, w_j⟩|/2 for all j ≠ i. Since min_{|v|=1} max_j |⟨v,w_j⟩| = 1/√8 (tetrahedral axes of u_i^⊥),
the dangerous midpoints lie in the five shifted cones a + u_i/√20 + C_i (tips at distance 1/√20 from a).
Crux (type 3, r = 1/3, unit contact triangle): midpoints −p_k/2 have |·| = R/2 = 0.2887 = √(r − 1/4) (maximal), and their
circumradius 0.2887 > 1/√20 ⇒ Lemma A alone never covers the crux.

## 3. Critical structure at r = 3/10 — proved
Equality in Lemma A at r = 3/10 (a = c): |x|² = |y|² = r and (x̂, ŷ) = (d_jk, d_lm), d_jk = −(u_j+u_k)/|u_j+u_k|,
{j,k,l,m} = complement of the cone index i. The 15 critical pairs = edges of the Petersen graph KG(5,2) on the 10
directions d_jk; critical midpoint = (R/√6) u_i, critical direction ⟂ u_i along one of the 3 tetrahedral axes of u_i^⊥.
**Theorem (r = 3/10 exactly).** Every compact K with diam 1 and min-ball radius² exactly 3/10 splits into 5 parts.
Proof sketch: a unit pair in a closed cone must be a contact pair at a Petersen position (equality). Contact diametral
pairs have v ⊥ m, |m| = √(r−1/4): by Lemma DP they form a Lipschitz image of a subset of S³ inside the 5-manifold of
pairs at angle 131.81°; Q ↦ Q(d_jk, d_lm) is a submersion SO(4) → that 5-manifold (stabiliser SO(2)); preimages of
null sets are null, so a.e. rotation Q has no critical pair of K in a closed cone; compactness gives diameters < 1. ∎
(Lean cost: measure theory on SO(4) — heavy; value: closes the left endpoint only.)

## 4. Near-critical tolerances scale like √ε (proved computation) ⇒ rotation-only extension is tiny
For cone i, ν_j = ⟨v, w_j⟩; |v|² = 2(|ν|² − (Σν)²/5); min_{μ ≥ |ν|/2} |m|² ≥ g(ν) = 1/4 − 2PN/5
(P, N = sums of positive / |negative| ν_j; valid where the KKT sign condition holds). Expanding at ν* = (1,1,−1,−1)/√8 with
s = δ1+δ2, t = δ3+δ4, d12, d34: g − 1/20 = (3/25)(s+t)² + (1/5)(d12² + d34²) (positive definite on the 3 free directions).
So at r = 3/10 + ε a blocking pair may deviate by angle ≈ 3√ε from the critical axis. A finite-rotation CSP with ball
tolerances is useless beyond ε ≈ 10⁻³; a Haar-measure bound gives bad measure O(ε) with a large constant (R009 verdict
"small analytic extension" confirmed).
