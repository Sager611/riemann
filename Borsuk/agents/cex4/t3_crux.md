# cex4 — type-3 crux: is β₅(Ω₃) ≥ 1 at r = 1/3?

Ω₃ = B(0, √(1/3)) ∩ ⋂ B(p_i, 1), p_1, p_2, p_3 a unit equilateral triangle on a great circle (circumradius √(1/3)): the
outer body of the three-contact configuration at the top of the type-3 range (three contacts hold the centre only for
r ≤ 1/3). A contacts-only rule at the crux is a partition of Ω₃ into 5 parts of diameter < 1; it exists iff β₅(Ω₃) < 1.
Earlier (crux, sampled CEGAR): UNSAT 0.98, COL 0.99; convex partitions ≈ 1.03 (R040). Prediction P-T3 and trigger: [local file].

## Exact facts (elementary)
- Each point of Ω₃ is at distance ≥ 1 from at most one contact, except the contacts themselves: |x − p_1|, |x − p_2| ≥ 1 and
  |x|² ≤ 1/3 force x = p_3 (write x = αp_3 + w, w ⊥ plane: |w|² = (1 − α)(2 + α)/3 ≥ 0 and |x|² = (2 − α)/3 ≤ 1/3 give α = 1).
- So p_i conflicts exactly with Σ_i = S(p_i, 1) ∩ Ω₃ ⊂ {⟨x, p_i⟩ ≤ −1/6} (a cap of S(p_i, 1) containing p_j, p_k), and the
  three contacts need three different parts. On the circumsphere, distance 1 ⟺ angle 120°; Ω₃ ∩ S(0, √(1/3)) = points within
  120° of every contact.
- Rational model: (0,0,0,0), (1,0,0,0), (½,½,½,½) minus the centroid (½,⅙,⅙,⅙): exact unit triangle, r = 1/3 (t3_cert.py).

## Numerical results (body_cegar.py; remote unless stated)
| body | t | result |
|---|---|---|
| Ω₃ | 0.9 | UNSAT, 130 points (local) |
| Ω₃ ∩ sphere | 0.95 | UNSAT, 253 points (local) |
| Ω₃ | 1.002, 1.005, 1.01 | STALL at 320–440 points (greedy extension colours all 20,000 candidates); the stall colourings put all three contacts in one class (allowed for t > 1) |
| Ω₃ | 0.985 | UNSAT, 1,442 points |
| Ω₃ | 0.99 | UNSAT, 2,298 points (frame body x3, x4 ≤ ½: 2,303 points; DRAT certificate at T = 0.98999 running) |
| Ω₃ | 0.995 | growing past 4,600 points (kill values ≈ 1.005) |
| Ω₃, Ω₃ + frame | 1.0 | 7 runs to 6,000 points: no UNSAT, no STALL (kill values 1.005–1.03) |
| 6,000-point sets of the t = 1.0 runs | 0.999 | 5-colourable (SAT in 12 s); 0.995: hard (running) |
| Ω₃ ∩ sphere | 0.99 / 1.0 | growing past 2,150 points / STALL at 315 points |
- The SAT colouring of a 6,000-point set at 0.999 (class diameters ≤ 0.99892 on the sample) extends greedily to 20,000 random
  points of Ω₃ at threshold 1 except 8 points (worst 1.00215): partitions with max diameter ≈ 1.002 exist numerically.
- Its structure (t3_table.py): core points (|a| ≤ 0.15) are split by the angle ψ of b into four sectors ([300°, 30°), [30°, 90°),
  [90°, 210°), [210°, 300°)); for |a| > 0.15 the sector boundaries move with the a-sector (which contact a points to), and the
  third contact's neighbourhood carries the fifth class. Contact k's colour is absent from its far face Σ_k (as it must be).
- Reading: β₅(Ω₃) ∈ [0.99, ≈1.002]. No exact obstruction at 1 (prediction holds); the crux outer body is critical to within
  ≈ 1 %: a contacts-only rule, if any, has ≤ 1 % room; X-dependent rules are needed for a robust proof.
Artefact found and fixed: two of the three float contact distances are 0.9999999999999999 and 0.9999999999999998 < 1, so the
first runs at t = 1.0 treated two contact pairs as non-far (a relaxation; their UNSAT would still be valid). Runs t3x_*
count contact pairs at distance 1 ± 10⁻⁹ as far.

## Band version (crux's F3, Lemma B): classes may contain pairs > 1
- **CERTIFIED** (band_cert.py + independent band_check.py, kissat + drat-trim): 391 points of crux's exact instance (contacts in
  Q(√3), 388 rational points exactly in Ω₃^fr = Ω₃ ∩ {|x3| ≤ ½, x4 ≤ ½}) whose band graph on exact distances in [0.94999995, 1]
  (7,991 edges incl. the three contact pairs) is not 5-colourable ⇒ no cover of Ω₃^fr by 5 closed classes avoids the band
  [0.95, 1] inside classes. (crux later certified the stronger [0.9799, 1] with 2,203 points.) Files aws/bandcert_095.json,
  crux/pair/cex4_band095_cert.json. Point structure: 202 on the circumsphere, 144 on the contact spheres S(p_k, 1), 22 on the
  frame, 47 interior.
- Band CEGAR (band_cegar.py, numerical): UNSAT at 0.96 (655 points) and 0.97 (1,016); at 0.99 and 0.995 two/one runs reached
  8,000 points without UNSAT or STALL (kill values 0.998 / 0.9966).
- cex4's far-UNSAT 0.99 set (2,298 points) is band-colourable at [0.99, 1] (47,138 band edges of 557,209 far edges).
- Exact unit graph only (lattice_unit.py: (1/k)ℤ⁴ ∩ Ω₃, exact unit pairs): 5-colourable for k = 6, 12, 18 (45,124 points,
  394,167 unit edges) in < 1 s — unit pairs alone are far from critical.

## X-dependent rules (crux's TRI2) — adversary notes
- Minkowski form (for the contact pair p, q with third contact r): y ∈ N(p) ↦ U_y = (ν_y, A_y, √3δ_y), A_y = μ_r(y) + δ_y,
  ⟨U_y, U_y⟩ = 1 − B_y² (B_y = μ_q(y) + δ_y, A + B = 1 + 3δ), signature (+, +, +, −). Every cross pair y ∈ N(p), z ∈ N(q)
  has ⟨U_y, U_z⟩ ≥ 0, with equality exactly for edges (crux's cross-edge identity). Within N(p): ⟨U_y, U_y′⟩ + B_yB_y′ ≥ 0.
- Edge angles (edge_angle computation): the b-angle difference of a cross edge is ≥ 90°; it approaches 90° only for
  near-contact points (A → 0, tiny b); for depth δ = δ′ = 0.05 it is ≥ 114°, for δ ≥ 0.1 only antiparallel edges exist.
- Spike picture: a near-contact point z ∈ N(q) (z ≈ p, tiny b at angle ψ₀) is adjacent to the points of N(p) on its dual
  circle: b-angle ≈ ψ₀ ± 90° for large b, up to ψ₀ + 180° for b → 0. So TRI2-blocking configurations need near-contact and
  near-planar (Reuleaux-arc) points with tiny b — the 'fat contact' points that crux's next rule colours with contact colours.

## Finite crux sets (diameter ≤ 1): far from counterexamples (numerical, 2026-12-02 07:36 UTC)
- dcegar.py (kill points restricted to the admissible region ⋂ B(y, 1) ∩ B(0, √⅓)): contacts + random / d3b seeds STALL at
  t = 0.9 (349, 548 pts), 0.95 (74, 341, 625), 0.97 (721); ball-like seed (contacts + 400 points of B(0, ½) ∩ Ω₃): STALL at 0.92
  (618), growing at 0.88 / 0.90 (≈ 2,500 pts; kill values 0.899 / 0.913).
- complete_body.py: greedy completions (11–13k points, diam = 1) 5-colourable at 0.95–0.995 in ≤ 1.3 s.
- Reading: admissible finite crux sets have β₅ ≲ 0.92 (ball-like sets ≈ 0.9, like the 4-ball's 0.913); rules using the set
  have ≈ 8 % room. Prediction P-D (STALL at 0.95) holds.
