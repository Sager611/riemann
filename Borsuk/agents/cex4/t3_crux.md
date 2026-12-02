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
