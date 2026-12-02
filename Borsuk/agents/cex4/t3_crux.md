# cex4 — type-3 crux: is β₅(Ω₃) ≥ 1 at r = 1/3?

Ω₃ = B(0, √(1/3)) ∩ ⋂ B(p_i, 1), p_1, p_2, p_3 a unit equilateral triangle on a great circle (circumradius √(1/3)): the
outer body of the three-contact configuration at the top of the type-3 range (three contacts hold the centre only for
r ≤ 1/3). A contacts-only rule at the crux is a partition of Ω₃ into 5 parts of diameter < 1; it exists iff β₅(Ω₃) < 1.
Earlier (crux, sampled CEGAR): UNSAT 0.98, COL 0.99; convex partitions ≈ 1.03 (R040). Prediction P-T3 and trigger: STATUS.md.

## Exact facts (elementary)
- Each point of Ω₃ is at distance ≥ 1 from at most one contact, except the contacts themselves: |x − p_1|, |x − p_2| ≥ 1 and
  |x|² ≤ 1/3 force x = p_3 (write x = αp_3 + w, w ⊥ plane: |w|² = (1 − α)(2 + α)/3 ≥ 0 and |x|² = (2 − α)/3 ≤ 1/3 give α = 1).
- So p_i conflicts exactly with Σ_i = S(p_i, 1) ∩ Ω₃ ⊂ {⟨x, p_i⟩ ≤ −1/6} (a cap of S(p_i, 1) containing p_j, p_k), and the
  three contacts need three different parts. On the circumsphere, distance 1 ⟺ angle 120°; Ω₃ ∩ S(0, √(1/3)) = points within
  120° of every contact.
- Rational model: (0,0,0,0), (1,0,0,0), (½,½,½,½) minus the centroid (½,⅙,⅙,⅙): exact unit triangle, r = 1/3 (t3_cert.py).

## Numerical results (body_cegar.py; AWS unless stated)
| body | t | result |
|---|---|---|
| Ω₃ | 0.9 | UNSAT, 130 points (local) |
| Ω₃ ∩ sphere | 0.95 | UNSAT, 253 points (local) |
| Ω₃ | 1.002, 1.005, 1.01 | STALL at 320–440 points (greedy extension colours all 20,000 candidates); the stall colourings put all three contacts in one class (allowed for t > 1) |
| Ω₃ | 0.99, 1.0 | growing (3,300 points at 03:43, kill values 1.005–1.03) |
Artefact found and fixed: two of the three float contact distances are 0.9999999999999999 and 0.9999999999999998 < 1, so the
first runs at t = 1.0 treated two contact pairs as non-far (a relaxation; their UNSAT would still be valid). Runs t3x_*
count contact pairs at distance 1 ± 10⁻⁹ as far.
