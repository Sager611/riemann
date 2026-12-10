# Certified lower bound for E_1 of the contact star at r = 1/3 (cex4; cert_star.py)

Purpose (review 2013): an exact admissible set that bounds from below every union-bound claim at the equilateral endpoint.
Decision: any claimed bound sup_X E_1(X) ≤ B at r = 1/3 with B < L is refuted by X_0; UB's room at r = 1/3 is at most 1/L.

## Set (exact, compact)
R² = 1/3; p, q, r on the circle of radius R in a 2-plane through 0, at 120° (|p − q| = |q − r| = |r − p| = 1).
Σ_p = {x : |x| = R, |x − p| = 1}; X_0 = {p} ∪ Σ_p (q, r ∈ Σ_p).
- On S(0, R): |x − y|² = (2/3)(1 − cos∠xoy), so |x − y| ≤ 1 ⇔ ∠xoy ≤ 120°, with equality iff = 120°.
- Σ_p = directions at exactly 120° from p̂ = the sphere of angular radius 60° about −p̂. Two of its points are within 120°, with
  equality iff they are symmetric about −p̂ ('antipodal on Σ_p'); p is at exactly 120° from all of Σ_p.
- Hence diam X_0 = 1, X_0 ⊂ S(0, R), 0 ∈ conv{p, q, r}: circumradius R, centre 0, three contacts p, q, r (Open3 at r = 1/3).
- Diametral pairs: (p, y), y ∈ Σ_p, and the antipodal pairs (y, y*) of Σ_p; no others.

## Reduction (exact)
Fan F_Q: closed cells QC_k, C_k = {z : ⟨z, v_k⟩ ≥ ⟨z, v_j⟩ ∀j}, v_0..v_4 a unit regular simplex, Q Haar on O(4); each C_k ∩ S³ is
geodesically convex with angular diameter arccos(−2/3) < 180°.
1. A closed cell holding (p, y), y ∈ Σ_p, contains p̂; a closed cell holding an antipodal pair y, y* contains their midpoint direction
   −p̂. No cell contains both p̂ and −p̂. So E_1(X_0) = P[(i)] + P[(ii)], (i): the cell of p̂ meets Σ_p, (ii): the cell of −p̂ holds an
   antipodal pair of Σ_p (the cell of ±p̂ is unique almost surely).
2. (i) ⇔ the cell C of p̂ contains a unit v with ⟨p̂, v⟩ ≤ −1/2 (⇐: the arc p̂ → v lies in C and crosses ⟨p̂, ·⟩ = −1/2, a direction
   of Σ_p). (ii) ⇔ the cell C of c = −p̂ contains c/2 ± (√3/2)e for a unit e ⊥ c (these are the directions of antipodal pairs).
3. Q⁻¹p̂ and −Q⁻¹p̂ are uniform on S³. So E_1(X_0) = P_u[A(u)] + P_u[B(u)] for the FIXED fan, u uniform, with
   A(u): the cell C(u) contains a unit v, ⟨u, v⟩ ≤ −1/2;  B(u): C(u) contains u/2 ± (√3/2)e for a unit e ⊥ u.
   The simplex symmetries permute the cells, so P_u[A] = 5 μ(A ∩ C_0)/(2π²), P_u[B] = 5 μ(B ∩ C_0)/(2π²).

## Certificate (cert_star.py)
- Chart: n(z) = v_0 + Bz (B: orthonormal basis of v_0^⊥), u = n/|n|, dμ = (1 + |z|²)^{−2} dz on S³; C_0 = {z : ⟨z, B^T v_j⟩ ≤ 5/4}.
- Boxes in z, adaptively bisected. A box counts with measure vol·(1 + max_box |z|²)^{−2} iff it lies in C_0 with margin η and:
  - A: a fixed v* = P_K(−u_c)/|P_K(−u_c)| (K = cone(−v_1..−v_4) = C_0, u_c the box-centre direction; exact KKT projection) satisfies
    ⟨v_0, v*⟩ + ⟨z, B^T v*⟩ + |n(z)|/2 ≤ −η at the 8 corners. The left side is convex in z, so ⟨u, v*⟩ ≤ −1/2 on the whole box.
  - B: a fixed f_0 (the farthest vertex of {e ⊥ u_c : |⟨e, w_j⟩| ≤ ⟨u_c, w_j⟩}, w_j = v_0 − v_j, normalised) satisfies, in
    interval arithmetic over the box, √3 |H_j N² − F G_j| ≤ G_j^lo √(|f_0|² N²_lo − F²_hi) − η for j = 1..4 (F = ⟨f_0, n⟩,
    G_j = ⟨n, w_j⟩, H_j = ⟨f_0, w_j⟩, N² = |n|²). Then e = P_{u^⊥} f_0/|P_{u^⊥} f_0| gives |⟨e, w_j⟩| ≤ ⟨u, w_j⟩/√3, i.e.
    u/2 ± (√3/2)e ∈ C_0, for every u of the box.
- Rounding: η = 10⁻⁹ against floating errors < 10⁻¹³ in every evaluated expression (O(10)-sized terms, < 100 operations); the
  float simplex and basis differ from exact ones by < 10⁻¹⁵, which η also absorbs.
- Refinement (not part of the proof): boxes are dropped when the centre slack proves (A: the projection norm is 1-Lipschitz in u and
  u is (1 + |z|²)^{−1/2}-Lipschitz in z) or suggests (B: heuristic constant 4) that the box misses the event; dropping only lowers L.

## Numbers
Exact-test Monte Carlo (40,312 directions in C_0): P(A) = 0.2023, P(B) = 0.1996 (star_family.py: 0.2017 / 0.1988; star_exact.py 0.2027 / 0.2025).
Certified: see [local file] / aws/cstar_L*.out.
