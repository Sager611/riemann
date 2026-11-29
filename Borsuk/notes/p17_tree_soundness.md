# P17 — soundness of the rigorous support trees (own lemmas, 2026-11-29)

Setting. K ⊂ ℝ⁴ is a body of constant width 1 (Lemma W1) contained in a root body Ω = ⋂ balls ∩ ⋂ halfspaces with exact (dyadic) data; R ≥ max_{x∈Ω} |x| and 1 − R ≤ h_K(v) ≤ R for unit v (B(0, 1−R) ⊂ K ⊂ B(0, R) when 0 is the circumcentre).

**T1 (support intervals).** For a unit vector v and lo ≤ h_K(v) ≤ hi: K ⊂ {lo − 1 ≤ ⟨x, v⟩ ≤ hi}, because h_K(−v) = 1 − h_K(v) ≥ 1 − hi... precisely ⟨x, v⟩ ≥ −h_K(−v) = h_K(v) − 1 ≥ lo − 1. Splitting [lo, hi] at any m gives two exhaustive cases.

**T2 (support witnesses).** Let N ⊇ K be the current node body. The support point x(v) ∈ K satisfies ⟨x(v), v⟩ = h_K(v) ∈ [lo, hi] and x(v) − v ∈ K. Hence x(v) ∈ T := N ∩ {lo ≤ ⟨x,v⟩ ≤ hi} ∩ (Ω + v). If T ⊂ B(c, r) then K ⊂ B(c, 1 + r) ∩ B(c − v, 1 + r) (diam K = 1). If T = ∅ the case is impossible. Any subset of witness balls may be kept (each is a valid constraint).

**T3 (fan leaf).** For apex c and directions E₁..E₅ (exact), the closed cones C_j = {x : ⟨x − c, E_j − E_k⟩ ≥ 0 ∀k} cover ℝ⁴. If diam(N ∩ C_j) < 1 for every j, then K ∩ C_j (j = 1..5) are 5 parts of K of diameter < 1.

**T4 (infeasible leaf).** If diam N < 1 then no K of diameter 1 lies in N; if lo > hi after intersecting with certified bounds h_N(v) ≤ hN, h_N(−v) ≤ hN′ (so lo ≥ 1 − hN′, hi ≤ hN), the case is impossible.

**Certificates (Borsuk/code/cert3.c).** Diameter bounds (T3, T4), the enclosing radius r of T2 (max distance between T and {c}), support bounds h_N(v) ≤ · (T4) and emptiness (some u with certified h(u) + h(−u) < 0) are all weak-duality bounds evaluated in outward-rounded interval arithmetic. Split directions are rational unit vectors (inverse stereographic projection of a dyadic point), so all constraint data are exact doubles.

**Root bodies.** Ω₃ (ρ = 1/3, d₀ = 2): B(0, 1/√3) ∩ ⋂ B(Pᵢ, 1) ∩ {|x₃| ≤ ½, x₄ ≤ ½}, enlarged to dyadic data (radii rounded up); initial intervals h_K(e₃) = ½ (frame + constant width) and h_K(e₄) ∈ [1 − R, ½]. For u-boxes: Ω_Q of Tolmachev's Lemma omega (Borsuk/code/omegaq.py, rigorous interval enclosure).
