# T4h — the four-contact cap rule with the contact 3-space off the centre (agent crux) — CERTIFIED, not refereed

**Statement.** K ⊂ ℝ⁴, diam K ≤ 1, K ⊂ B̄(o, √r). p1..p4 ∈ K affinely independent with |p_i − o|² = r; H = aff(p1..p4); n the unit
normal of H oriented so that max_K ⟨x − o, n⟩ ≤ ½ (one orientation works since the width of K is ≤ 1); h := ⟨p_1 − o, n⟩;
o′ = o + h n (foot of o on H); ρ := r − h² (circumradius² of p1..p4 inside H). Assume r ≥ 3/8, o′ ∈ conv(p1..p4) and
−13/256 ≤ h ≤ 1/16. Put C = −15/64 if h < 0 and C = −13/64 if h ≥ 0. Then the five sets
A0 = {x ∈ K : ⟨x − o, n⟩ ≤ C} and A_i = {x ∈ K : ⟨x − o, n⟩ ≥ C, π(x) in the Voronoi cell of p_i within H} (π = orthogonal
projection to H) have diameter < 1.

**Proof.** As T4 (T4_note.md: Lemma D4 dual bound, Lemma S4 defect simplex, Lemma V4 vertex reduction, patch certificate) with
the contacts at height h: coordinates x = (y, z), z = ⟨x − o, n⟩, p_a = (q_a, h), |q_a|² = ρ. Constraints: S0 h² + ⟨g, ε⟩ − gᵀEg − z² ≥ 0
(circumball), S1..S4 with (z − h)² in place of z². The dual bound acquires ζ → ζ + 2hΘ′ and + h²(θ0 − Θ′) (Θ′ = θ1 + … + θ4);
for fixed multipliers it is convex in h (coefficient θ0²/Θ ≥ 0), so the certificate evaluates both endpoints of each h-interval
(hull). S4 applies to q1..q4 in H (circumcentre o′ ∈ conv): Σs ≤ d4(ρ0) with ρ0 = 3/8 − h_max² of the piece.

| piece | h | C | ρ0 | D ≥ d4(ρ0) | patches | result |
|---|---|---|---|---|---|---|
| A_lo | [−13/256, −3/128] | −15/64 | 3/8 − (13/256)² | 11/256 (d4 = 0.042129) | 19,744 | ALL OK |
| A_hi | [−3/128, 0] | −15/64 | 3/8 − (3/128)² | 19/2048 (d4 = 0.008828) | 13,120 | ALL OK |
| B | [0, 1/16] | −13/64 | 3/8 − 1/256 | 17/256 (d4 = 0.064516) | 19,648 | ALL OK |

Files: t4vert.c (input `r0 D C ZT minsig maxpatch verbose HLO HHI`; without HLO HHI it is the T4 certifier, regression ALL OK
23,440), cert/t4h_{Alo,Ahi,B}.{in,out}. One unsplit run h ∈ [−13/256, 0] failed at 3 patches (bound +1e-5…+8e-5, the h-hull
loses sharpness); splitting at −3/128 fixed it. Numerical adversary (crux_adv4h.py, SLSQP; remote h3/h4, r ∈ [0.3751, 0.3901]):
h ∈ [−0.05, 0], C = −0.24: 0.9906; h ∈ [0, 0.065], C = −0.20: 0.984; h ∈ [−0.075, 0]: ≥ 1.003 for every C (fails).

**Use for five contacts (R5, r ∈ [3/8, 0.38305]; now p7cert's regime).** o = Σλ_i p_i; drop index m, H = aff(others):
h = −λ_m z_m/(1 − λ_m), z_m = ⟨p_m − o, n⟩ ∈ [−√r, ½], and |h| = λ_m·dist(p_m, H). Hence h ∈ [−13/256, 1/16] if λ_m ≤ 0.0915, or
if p_m lies within δ of another contact with λ_m δ ≤ 13/256 (split apex F2). o′ ∈ conv(others) holds e.g. when λ_m = min λ and
the tetrahedron of the others has all heights ≥ ½ (π(p_m) is within 1 of each vertex, so its barycentric coordinates are
≥ −(1 − ht)/ht ≥ −1). So T4h settles the light-contact and split-apex parts of R5 near 3/8 (where power cells fail).
Status: certified (interval arithmetic, fail-closed), NOT refereed.
