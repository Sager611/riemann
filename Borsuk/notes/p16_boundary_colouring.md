# P16 — boundary colouring of constant-width bodies (own lemmas, 2026-11-29)

**Lemma B (boundary colouring).** Let K ⊂ ℝⁿ have constant width 1. K splits into k parts of diameter < 1 iff ∂K is covered by k closed sets none of which contains a diametral pair (|p − q| = 1).
Proof. (⇐) Fix c ∈ int K and put P_j = ⋃_{a ∈ A_j} [c, a]. Every x ∈ K lies on a segment from c to ∂K, so the P_j cover K. For u ∈ [c, a], v ∈ [c, a′] convexity of the norm gives |u − v| ≤ max(|a − a′|, |a − c|, |a′ − c|). |a − c| < 1 because an interior point has no point at distance diam K; |a − a′| < 1 on A_j × A_j by hypothesis; by compactness the maxima are < 1. (⇒) Intersect the closures of the parts with ∂K. ∎

**Facts for constant width 1.** K − K = B(0, 1), so h_K(n) + h_K(−n) = 1 and the Hessian of h_K on S^{n−1} lies between 0 and I: the support map x(n) = ∇h_K(n) is 1-Lipschitz, x(−n) = x(n) − n, and the diametral pairs are exactly {(x(n), x(−n))}. A point p has normal cone N_p = x⁻¹(p); its opposite face is p − N_p.

**Colourings through a direction map.** For a continuous ν: ∂K → S³ and a closed cover V₁..V₅ of S³, A_j = ν⁻¹(V_j) are closed; they fail only at diametral pairs with ν(p), ν(q) in a common V_j. Radial ν from the circumcentre: diametral pairs subtend ≥ 2 arcsin(1/(2R)) ≥ 131.81° (the simplex-cell diameter) iff ρ ≤ 3/10. The simplex Voronoi cells of S³ have angular diameter 131.81° (opposite edge midpoints); no 5-cover with smaller diameter was found (R036).

**Normal-space colouring.** With ν replaced by the normal cones (A_j = {p : N_p ∩ V_j ≠ ∅}), a diametral pair (p, q) with direction n (n ∈ N_p, −n ∈ N_q) is bad only if diam N_p + diam N_q ≥ 180° − 131.81° = 48.19°: only pairs of two singular points matter (cf. R009). Normal cones lie in caps of radius arccos((s² + 1 − R²)/(2s)) around p̂ (s = |p|), at most 30° at ρ = 1/3.

**Danger set (apex at the circumcentre).** A diametral pair inside a simplex cone needs both points in the shell |x| ≥ r_min(R) (0.518 at ρ = 1/3) and its double normal must pass at distance ∈ [0.224, 0.289] from 0 (at ρ = 1/3, h ≈ ½).
