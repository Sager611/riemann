# BARRIER2.md — the local barrier for REVERSAL-CLOSED Lemma-M families (the class M1 actually uses) (agent a research track, 3 Dec 2026)

Labels: PROVED / CERTIFIED / NUMERICAL.  Why this file: the fresh review of HOPF.md (review_hopf_1.md, PASS WITH FIXES) found that
ub's M1 orients each captured chord ("after possibly swapping x, y") and then applies Lemma M to the oriented chords, i.e. it uses
Lemma M in EVERY orientation.  Chords of a real set satisfy this; the Hopf field does not (the chords indexed by u and −u have the
same line direction and midpoints ±ciu).  So HOPF.md bars only arguments for ORDERED families; this file bars M1's own class.

## 1. Class and family
𝔽ᴿ(r): sets 𝒞 of unordered pairs {x, y} with (S) |x|, |y| ≤ √r, |x − y| = 1, and (Mᴿ) |m − m'| ≤ ½·min(|u − u'|, |u + u'|) for any two
chords (u = x − y in either orientation).  The unit chords of any compact X ⊂ B̄(0,√r) with diam X ≤ 1 form a member of 𝔽ᴿ(r)
(ub's Lemma M applied to every ordered pair).  M1's proof (Lemmas C, K, cap lemma, Jung) uses only (S) and (Mᴿ).
Review: fresh reviewer 2026-12-03 ≈14:00 UTC (review_barrier2_1.md): A, E, F PASS WITH FIXES (applied below), B, C, D PASS.
**Hopf field on a cap.** 1/4 < r ≤ 1/2, so 0 < c = √(r − 1/4) ≤ 1/2; ρ = arctan(1/(2c)) (< π/2); D = {u ∈ S³ : ∠(u, 1) ≤ ρ};
θ_r = chord angle, cos θ_r = 1 − 1/(2r), sin θ_r = c/r;
  H_r^D = { {c·iu + u/2, c·iu − u/2} : u ∈ D }   (i = left multiplication by the quaternion i).
**Lemma (PROVED).** H_r^D ∈ 𝔽ᴿ(r). *Proof.* (S) as in HOPF.md. For u, v ∈ D at angle θ ≤ 2ρ: |m_u − m_v| = c|u − v| = 2c sin(θ/2);
½|u − v| = sin(θ/2) ≥ 2c sin(θ/2) as c ≤ 1/2; ½|u + v| = cos(θ/2) ≥ 2c sin(θ/2) ⟺ tan(θ/2) ≤ 1/(2c) = tan ρ ⟺ θ ≤ 2ρ. ∎
(D contains no antipodal pair, so no two chords share a line direction, as for real sets.)

## 2. Reduction (PROVED)
Q(v) = p v q̄. As in HOPF.md §2, Q⁻¹ maps the chord with index u to the left-ι′ chord with index u′ = p̄uq (ι′ = p̄ip), and u ∈ D ⟺
u′ ∈ cap(g, ρ) with g = p̄q.  Hence cell 0 of QF holds a chord of H_r^D ⟺ g ∈ N_ρ(K(ι′)), where
  K(ι′) = {u′ ∈ S³ : c ι′u′ + u′/2 and c ι′u′ − u′/2 lie in the fixed cell T₀}
(a pointed closed convex cone ∩ S³: preimage of the pointed cone T₀ under the invertible maps c L_ι′ ± I/2).  For Haar (p, q),
ι′ is uniform on S², g is uniform on S³ and independent of ι′ (q is independent of p).  So
  P(cell 0 bad) = E_ι′[vol N_ρ(K(ι′))] / (2π²),   E₁(H_r^D) = 5·P(cell 0 bad)
(even vertex permutations are rotations permuting the cells transitively; O(4) gives the same fans as SO(4), HOPF.md §2(iv)).
**Witness lemma.** If w ∈ ℝ⁴ \ {0} has ⟨w, d_j⟩ > 0 and ⟨cos θ_r w + sin θ_r ι′w, d_j⟩ > 0 (j = 1..4, d_j = V₀ − V_j), then
e^{−ι′α}ŵ ∈ K(ι′), α = (π − θ_r)/2.  Two witnesses w₁, w₂ valid on a whole ι′-cell give two points of K(ι′) at the FIXED angle
ℓ = ∠(w₁, w₂) (left multiplication is an isometry), hence the geodesic segment between them, and for ℓ ≤ π, ρ < π/2:
  vol N_ρ(K(ι′)) ≥ V(ρ) + π ℓ sin²ρ,   V(ρ) = π(2ρ − sin 2ρ),  sin²ρ = 1/(4r),  sin 2ρ = c/r.
(Coordinates x = (cos s cos θ, cos s sin θ, sin s cos ψ, sin s sin ψ) around the great circle of the segment, volume element
cos s sin s ds dθ dψ: the slab {s ≤ ρ, 0 ≤ θ ≤ ℓ} has volume π ℓ sin²ρ; the outer halves of the balls of radius ρ at the two ends
lie in θ ∈ (−π/2, 0) and (ℓ, ℓ + π/2), disjoint from the slab and from each other for ℓ ≤ π, each of volume V(ρ)/2.)

## 3. Results
NUMERICAL (hopfcap_E.py; per rotation and cell exact: LP for the cone, convex maximisation of ⟨u, 1⟩ over it; 2,000 rotations):
| r | 0.31 | 0.314 | 0.316 | 0.318 | 0.32 | 0.325 | 1/3 |
|---|---|---|---|---|---|---|---|
| E₁(H_r^D) | 0.32 (400 rot.) | 0.729 | 0.934 | 1.142 | 1.303 | 1.59 (400) | 1.816 |
| P(some cell bad) | 0.30 | 0.635 | 0.779 | 0.875 | 0.925 | 0.97 | 0.9995 |
Sampled crossing estimate: E₁ = 1 near r ≈ 0.3167 (not a proved threshold). By the strict certified margins and continuity, E₁ > 1
also holds on some (unspecified) interval just below 1/3.  The certificate does not bar PCF: a floating-point check found one
rotation (of 2,000) whose five capture cones K_k all lie ≥ 61.27° from the cap centre (ρ = 60°), i.e. no bad cell — not validated.
CERTIFIED (hopfcap_cert.py, interval arithmetic; the code tests the interval lower endpoint > 1 before printing; the printed
six decimals are rounded to nearest, so the safe statement is): **E₁(H_r^D) ≥ 1.0592 > 1 at r = 1/3** (`hopfcap_cert.py 1 3 24 48 4`: certified
ι′-area fraction ≥ 0.9789, area-weighted mean certified segment 0.175, 5,604 LP rounds, 320 s; cert_hopfcap_third.out).
At r = 8/25 the same method certifies only E₁ ≥ 0.774 (area 69 %, mean segment 0.085: segments too short; a larger inscribed-ball
witness would be needed) — so below 1/3 the reversal-closed barrier is NUMERICAL (crossing ≈ 0.3167).
Other even (reversal-closed) fields are weaker: the "polar" field m(u) = c h(t)(−sin t, cos t·w) (polar_E.py; Borsuk–Ulam forces
zeros of every even tangent field) gives E₁ ≥ 0.42 / 0.64 / 0.73 at r = 0.31 / 0.32 / 1/3.

## 4. Consequences
- The local barrier recorded in NOGO (ub, MACHINERY §7: "Hopf chord field, E₁ ≥ 4.98 at 1/3") used a family outside M1's class.
  Corrected witness: H_r^D, E₁ ≥ 1.0592 at r = 1/3 (CERTIFIED; ≈ 1.82 sampled). Scope of the obstruction: a FIRST-MOMENT bound
  derived from (S) and Lemma M in both orientations (the M1 method: Lemma C single-chord geometry, Lemma K = Lemma M on re-oriented
  chords + projection + Jung) cannot give E₁ < 1 at r = 1/3 or above (the family stays valid for every larger radius bound), and
  (sampled) not above r ≈ 0.317. It says nothing against M1 at its proved radius, nor against UB(1) for genuine diameter-one sets.
- For ORDERED families the barrier is certified at r = 0.31 (E₁ > 1.106) and 0.315 (blocking) (HOPF.md).
- PCF (one good rotation): not barred by this certificate; whether some reversal-closed Lemma-M family blocks every fan at r ≤ 1/3
  is open.
