# a research track notes — n = 8 graph-first candidate: K3-blow-ups of the (3,5)-Ramsey graph (agent a research track, 2026-12-03)

## 0. Summary
- Nominee H = G13[K3] − {one vertex of block 0, one vertex of block 2}: 37 vertices, 245 edges, alpha 4, omega 6, chi 10,
  10-critical, not vertex-transitive. Passes every exact screen of the brief (§2).
- Realisation in R^8: numerically impossible (§3). Exactly impossible ON SPHERES (radius <= 1/sqrt2, e.g. the circumsphere):
  Theorem P13 (§4) — new polymatroid LP bound on orthogonal subspace representations of G13, exact certificate.
- Open: non-spherical realisations (§5).

## 1. Construction and why
G13 = Cay(Z13, ±{1,5}) is the unique (3,5)-Ramsey graph: triangle-free, alpha 4, 4-regular, arc-transitive
(Aut ⊇ x -> a x + b, a in <5> = {1,5,8,12}). G13[K3] (each vertex -> K3, each edge -> K_{3,3}) = Cay(Z39, ±{1,5,8,12,13,14,18})
has 39 vertices, alpha 4, chi = chi_3(G13) = 10 (39/4 > 9). Removing one vertex from 2 blocks keeps 37 = 4*9 + 1 > 4*9, so
chi stays 10 (counting with rounding: chi_f = 37/4 = 9.25, not topological). Both 37-vertex types (reduced blocks adjacent
{0,1} or non-adjacent {0,2}) are 10-critical (SAT: every H - e is 9-colourable). Nominee: {0,2} (out/g13k3_m02.jsonl).
Why this class: omega = 6 (no K7, K8: Moric-Pach and Lambda (A)-(C) vacuous); Lemma K (Theorem C) needs m > k(D - 2m),
false for blocks of size m = 3 in D = 9 (crit8 noted G[K_m], m <= 3, is untouched); alpha = 4 >= 3; theta(H-bar) ~ 7.25 < 9.

## 2. Exact screens (all files in out/, code in code/)
| screen | value | certificate / verifier |
|---|---|---|
| chi >= 10 | alpha(H) = 4, 37 > 36 | comb_cert_m02.json; comb_verify.py (own exhaustive alpha, no SAT) |
| chi <= 10 | explicit 10-colouring | same |
| 10-critical | 9-colourings of H - e, all 245 edges (each forces equal colours at e) | same |
| omega, K9 | omega = 6 | same |
| Aut | (S3)^11 x (S2)^2 x Z2, order 2,902,376,448; quotient (weighted G13) Aut = Z2, 7 vertex orbits | comb_cert.py |
| Moric-Pach (KP) | no K8 | kp_screen.py |
| Lambda (A)-(E) | no violation | link_screen.py -> link_m02.jsonl |
| rank screen iota | iota = 8 <= 9 (witness C5[K3]); max co-matching 6 | iota.py |
| Lemma V+ | theta(H-bar) <= 8 exactly (numeric 7.2516; dual SDP point, exact LDL) => all signed Hoffman ratios <= 8 | theta_cert.py -> theta_cert_m02.json |
| Lemma RV (RV_8) | holds: integer vectors in Z^8, every edge cosine <= -0.13 < -1/8 | rv_cert.py -> rv8_cert_m02.json; rv_verify.py |
| Lemma T (index) | Stiefel-Whitney height <= 4 (w^5 = 0 on Hom(K2,H)) | sw_index.py (aws/sw_m02.out); upper bound on ind not computed |
| Catlin / Theorem C | no homomorphism from C_{2k+1}[K4] (needs K8); C_{2k+1}[K_m] family lives in R^{2m} | — |
Note: the full G13[K3] FAILS RV_8 numerically (penalty 0.028, 20 starts) — only the 37-vertex critical subgraphs pass.
Signed Hoffman <= theta(H-bar): for B supported on E(H) and a strict vector colouring u (edges exactly -1/(t-1)),
M = diag(x) Gram(u) diag(x) (x top eigenvector) gives -lambda_max/(t-1) = <B,M> >= lambda_min.

## 3. Realisation numerics (num_screens.py; penalties as in agents/crit8 realize.py, coincidences allowed)
| graph | R^8 | R^9 | RV_8 |
|---|---|---|---|
| G13[K3] (39) | 2.284 (20 starts) | 1e-20 | 0.028 (fails) |
| H = G13[K3]−{0,2} (37) | 0.81992 (4,000 random starts + 200 homotopy starts from R^9 realisations squashed to R^8, all >= 0.8199) | — | 0 (t* in [0.13, 0.135)) |
| G13[K3]−{0,1} (37) | 0.8200 | — | 0 |
| Clebsch[K3] (48) | 3.652 | — | 0.539 |
Level-2 SOS, Z39-symmetric (agents/graph pipeline, remote 22 min, ): G13[K3]/R^8 FEASIBLE kappa = -0.00226 (theta-law:
theta-bar ~ 7.0 < 8). A feasible relaxation for G13[K3] restricts to H, so no degree-4 certificate exists for H either.

## 4. Spherical realisations: Theorem P13 (new)
**Lift (Lemma L / Lemma Z with eps = 0).** If X ⊂ R^8 realises H (unit edges, all distances <= 1, coincidences allowed)
and all points lie on a sphere S(o, rho) with rho <= 1/sqrt2 (in particular if all points lie on the boundary of their
minimal enclosing ball, whose radius is <= 2/3 by Jung; a common sphere of larger radius is NOT covered), then
z_x = (sqrt2 (x - o), sqrt(1 - 2 rho^2)) in R^9 are unit vectors with <z_x, z_y> = 1 - |x - y|^2: orthonormal on every
block and across adjacent blocks. So Y_v := span{z_x : x in B_v} (dim |B_v|) is an orthogonal subspace representation of
G13 in R^9 with sum of dims 37.
**Theorem P13.** Let (Y_v)_{v in Z13} be subspaces of R^D with Y_v ⊥ Y_w whenever w - v in {±1, ±5}. Then
sum_v dim Y_v <= (169/42) dim(sum_v Y_v) <= (169/42) D; for D <= 41 this is <= 4D (= alpha(G13) D, sharp: Kneser/coordinate
representations from 3-fold colourings reach 4D, e.g. D = 10, dims 3 (39 <= 40)).
Proof (computer-assisted, exact). r(S) = dim(sum_{v in S} Y_v) is a polymatroid (normalised, monotone, submodular:
dim(A+B) + dim(A∩B) = dim A + dim B). Orthogonality gives additivity r(S u S') = r(S) + r(S') whenever all pairs between S
and S' are edges (stars {v} x T, T ⊆ N(v); squares {v, v+6} x {v+1, v+5}). Averaging r over the automorphisms
x -> a x + b (a in <5>) keeps all constraints and sum_v r({v}); so it suffices to bound invariant r (198 orbit variables).
The LP max of 13 r({v}) subject to r(V) <= 1, elemental Shannon inequalities and additivity is 169/42; the dual is an
exact rational identity  (169/42) x_V − 13 x_single = sum mu_k s_k(x) + sum nu_j e_j(x), mu >= 0 (162 elemental rows,
4 additivity rows) — out/p13_cert.json (code/p13_cert.py), re-derived from scratch by code/p13_verify.py: CERTIFIED. ∎
**Elementary special case (Theorem S13, hand proof).** No 3-dim subspaces of R^9 (all v): C4 lemma — if Y_a ⊥ Y_b ⊥ Y_c ⊥
Y_d ⊥ Y_a then dim(Y_a ∩ Y_c) + dim(Y_b ∩ Y_d) >= sum dims − D (T = (Y_a ⊕ Y_b)^⊥: Y_c ⊂ Y_a ⊕ T, Y_d ⊂ Y_b ⊕ T, their
T-projections are orthogonal); on the 13 squares (v, v+1, v+6, v+5): i(v+1, v+5) + i(v, v+6) >= 3; inside Y_a the
intersections with Y_{a±4} (resp. Y_{a±6}) are orthogonal because a+4 ~ a−4 (a+6 ~ a−6), so sum_a i(a, a+4) <= floor(39/2)
= 19 and likewise for 6: 39 <= 38, contradiction. (This parity argument gives only sum <= 38 for D = 9, so the nominee
needs the LP.)
**Corollaries.** (a) H, and every subgraph of G13[K3] that is a union of >= 37 block vertices, has orthogonal rank >= 10
(no unit vectors in R^9 orthogonal on its edges). (b) No finite set lying on a sphere of radius <= 1/sqrt2 in R^8 (in
particular, on the boundary of its minimal enclosing ball) has a diameter graph receiving a homomorphism from H
(coincidences between non-adjacent vertices allowed): H has no spherical realisation of radius <= 1/sqrt2 in R^8. (c) Via Lemma L: no non-obtuse set in R^9 has an
orthogonality graph containing H (Q6 / c(9) for this family).
Numerics agree: subspace representations of G13 exist iff sum <= 4D in every tested case (code/subrep2.py: D = 4, 5, 6, 9, 10).
**Generic screen (code/orth_lp.py, LP value, float — exact certificate only for G13 so far).** Orthogonal packing ratio
lambda(G) := max sum_v dim Y_v / dim(sum Y) over the symmetrised polymatroid LP: C5: 2, C7: 3, G13: 169/42, Clebsch: 5
(= alpha in all but G13). A spherical realisation in R^d of a blow-up with block sizes s_v needs sum s_v <= lambda(G)(d+1):
so spherical K3-blow-up counting candidates over C5, C7 (Lemma (K) of crit8 recovered), G13 and Clebsch (sum 46 > 45) are
excluded in R^8 once the LP value is certified (G13: done).

## 5. Open: non-spherical realisations
The exact join relations hold in every realisation (U_v ⊥ U_w for the triangle planes, c_v − c_w ⊥ U_v + U_w,
|c_v − c_w|^2 = 1 − r_v^2 − r_w^2; NEW: in every square the centre diagonals are orthogonal, since opposite side lengths have
equal sums of squares), but the 9th coordinate of the lift is exact only when every block is equidistant from one point
o and the blocks lie on one sphere. Jung slack per K6 is 6 R^2 − 5/2 <= 1/6 (Theorem C used 1/18 per K8), and P13 has
margin 36.21 vs 37, so a robust version is not in reach by these estimates. Level-2 SOS is feasible (§3).
Dimension counting alone cannot do it (computed, code/comb_lp.py, code/hom_lp.py):
- Lorentzian lift (exact for every realisation): m_u in R^{9,1} with Gram M = J − D, orthonormal blocks, adjacent blocks
  orthogonal. The polymatroid LP (Shannon + additivity, total dimension 10) allows sum = 40.24 >= 37; adding the
  homogenised affine rank r_A = r_L − beta (<= 9, beta = [null vector b in span]) does not lower it (beta = 1 at the top).
- Homogenised affine rank r_A(S) = 1 + dim aff(S) (<= 9 in R^8) is additive on joined pairs EXCEPT when the two spheres
  are concentric (r_A^2 + r_B^2 = 1); e.g. a unit triangle and 3 points on a short arc of a great circle of its link sphere
  (radius^2 2/3) have r(A u B) = 5 = 3 + 3 − 1. With all non-edge instances allowed to fail by 1 the LP gives 42.1.
- Stars alone already give P13's 36.21 in the spherical case (squares not needed); the FULL stars (block v joined to all
  four neighbour blocks) are essential: with stars |T| <= 3 only, the LP gives 39 (code/poly_lp_sym.py MAXT).
- Exact meaning in R^8 (no lift): for the affine rank, the star (B_v, B_T) is additive iff B_v ∪ B_T is cospherical
  (beta = [b in span] = [not cospherical]; B_T lies on the link sphere of B_v, radius^2 2/3). On the circumsphere all
  closed stars are cospherical (the link set lies on link sphere ∩ circumsphere, a hyperplane section), which is why
  the spherical case closes. LP with a failing fraction s of the |T| >= 2 star instances (code/hom_lp.py, float):
  36.21 + ~6.8 s, crossing 37 at s ~ 0.115. So a realisation of H must have non-cospherical closed stars at a positive
  fraction (>= ~11.5%, averaged over the symmetry orbits) of its blocks. Structural, not a contradiction.
So a non-spherical exclusion must use the sign constraints 0 <= M_uv <= 1 on non-edges (diameter <= 1), which SOS level 2
uses but cannot exploit here (feasible).
Reopen trigger: a lemma excluding concentric joins (r_A^2 + r_B^2 = 1) between a block and a union of its neighbour
blocks inside a diameter-1 set in R^8 (then the affine-rank LP gives 36.21 for every realisation), or level-3 SOS.
