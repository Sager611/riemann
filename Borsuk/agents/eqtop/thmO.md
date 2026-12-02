# Theorem O: no orientable (0,1,2) structure in ℝ⁵ (agent eqtop, 2026-12-02; revised after review 1)

Context: schema.md §6–7. A (0,1,2)-GSS on an orientable surface would force b ≥ 7 in ℝ⁵ (support complex ℝP²₆ is forced,
and the degree rule needs a class with nonzero square). Theorem O shows such surfaces do not exist (C² embeddings).

## Statement
**Theorem O.** Let X ⊂ ℝ⁵ be a closed C² surface of diameter D, R(x) = {y ∈ X : |x − y| = D}. Assume
- (a) every R(x) =: C_x is a C¹ embedded circle, and the incidence F = {(x,y) : y ∈ C_x} is a closed C¹ 3-manifold whose two
  projections to X are C¹ circle bundles (so C_x varies C¹ with x);
- (b) for y ∈ C_x, C_x ∩ C_y is a single point (the third vertex of the triangle x, y, ·);
- (c) any two points of X have a common partner.
Then X is connected and non-orientable.

Application. A (0,1,2)-GSS (schema.md §2) satisfies (a) by (G1)–(G2), (b) by the depth-2 structure of R(x) (unique partners
inside R(x)), (c) by Theorem E(c). So its surface admits a map of mod-2 degree one onto ℝP² ≅ |ℝP²₆|: orientability supplies
no obstruction, and Theorem E's rules plus the degree rule cannot give b ≥ 7 for any C² (0,1,2)-GSS.

## Proof
**Connected.** Each C_z is connected; by (c) any two points lie on a common C_z.

**Step 1 (one class).** x ↦ C_x is continuous, so all C_x represent one ℓ ∈ H₁(X; F₂). If X is orientable, ℓ·ℓ = ⟨w₁, ℓ⟩ = 0.

**Step 2 (tangency).** Let a, b be partners and c the third vertex; by (b) C_a ∩ C_b = {c}. If the circles were transversal
at c, ℓ·ℓ = [C_a]·[C_b] = 1. So if X is orientable, T_c C_a = T_c C_b for every triangle {a, b, c}.

**Step 3 (first and second order).** Fix c. T = T_cX, N = T^⊥ (dim 3), II the second fundamental form at c,
q_n(h) := ⟨n, II(h,h)⟩ − |h|² for n ∈ N. Let w ∈ C_c and f(v) = |v − w|²; f|_X attains its maximum D² at c. In a C² chart
φ of X with φ(0) = c and dφ(0) an isometry onto T, f∘φ(u) = D² + 2⟨c − w, dφ(0)u⟩ + ½H(u,u) + o(|u|²) with
H(u,u) = 2|h|² + 2⟨c − w, II(h,h)⟩, h = dφ(0)u. Maximality gives n(w) := w − c ∈ N, |n(w)| = D, and H ≤ 0, i.e.
q_{n(w)} ⪰ 0. Along a C¹ parametrisation u(t) = tu₀ + o(t) of C_w near c (c ∈ C_w because w ∈ C_c; f ≡ D² on C_w),
0 = ½t²H(u₀,u₀) + o(t²), so q_{n(w)}(h) = 0 for h ∈ θ(w) := T_c C_w. Thus q_{n(w)} is positive semidefinite and singular, and
every nonzero null vector h has II(h,h) ≠ 0 (else q(h) = −|h|²).

**Step 4 (pencil is onto).** θ: C_c → P(T) is continuous and onto. Given a unit h ∈ T take v_k → c in X with
(v_k − c)/|v_k − c| → h; by (c) pick w_k ∈ C_c ∩ C_{v_k}; pass to w_k → w* ∈ C_c. In one local chart of the bundle (a), c and
v_k lie on one C¹-parametrised arc of C_{w_k} converging in C¹ to an arc of C_{w*}, so the secant directions converge to
θ(w*); thus h ∈ θ(w*).

**Step 5 (orientable ⇒ every point umbilic).** Let τ: C_c → C_c be the partner involution of the circle C_c (τw = third vertex
of c, w); it is continuous (its graph is closed, (b) gives uniqueness) and free. By Step 2 for the triangle {w, τw, c}
(C_w ∩ C_{τw} = {c}): θ(τw) = θ(w) for all w. Let L: N → Sym(T) (2×2 symmetric matrices in an orthonormal basis),
L(n) = (⟨n, II(e_i,e_j)⟩), so q_n ↔ L(n) − I; K = ker L. "Rank-0" means q_{n(w)} = 0, i.e. L(n(w)) = I.
- dim K = 3: q ≡ −I is never ⪰ 0. Impossible.
- dim K = 2, L(N) = ℝB₀. If B₀ ∉ ℝI: L(n) = I never holds, and each singular PSD λB₀ − I has an eigenline of B₀ as null
  line: θ takes ≤ 2 values, contradicting Step 4. If B₀ ∈ ℝI: **c is umbilic**, II(h,k) = ⟨h,k⟩v_c.
- dim K = 1, E = L(N) a plane.
  - I ∈ E, E = span(I, B₀), B₀ ∉ ℝI: null lines of rank-1 singular PSD forms (s−1)I + tB₀ are eigenlines of B₀; rank-0
    points lie on the line n₀ + K, which meets the sphere |n| = D (containing n(C_c)) in ≤ 2 points. So θ takes ≤ 2 values
    off ≤ 2 points of C_c: not onto. Impossible.
  - I ∉ E: no rank-0 points; q_{n(w)} = tξ⊗ξ (t > 0) with null line θ(w) = ξ^⊥, and q_{n(τw)} has the same null line, so
    L(n(w)), L(n(τw)) lie on the line I + ℝ·ξ⊗ξ, which is not contained in E (I ∉ E) and so meets E in ≤ 1 point. Hence
    n(τw) − n(w) ∈ K = ℝm, |m| = 1: n(τw) = n(w) + s(w)m with |s(w)| = |τw − w| = D; s is continuous, hence constant.
    Applying this to τw (τ² = id): n(w) = n(τw) + s m = n(w) + 2s m, so s = 0. Contradiction.
- dim K = 0: P := {n : q_n ⪰ 0} = L^{−1}(I + PSD) is a closed convex cone with apex n₀ = L^{−1}(I);
  ∂P ∖ {n₀} = ⊔_{[ξ] ∈ ℝP¹} ρ_ξ, ρ_ξ = {n₀ + tL^{−1}(ξ⊗ξ) : t > 0}, with null line ξ^⊥ on ρ_ξ. Every n(w) lies on ∂P (a
  singular PSD q_n with nonzero null vector h is lost by moving n against II(h,h) ≠ 0) and on the sphere S_D = {|n| = D};
  n(w) = n₀ for at most one w. For the other w (all but ≤ 2): n(w), n(τw) lie on the same open ray ρ_ξ (same null line),
  are distinct, and |n(w) − n(τw)| = D. The line of ρ_ξ meets S_D only in these two points, both on the open ray, so
  |n₀| > D and the line has distance (√3/2)D from 0. By Step 4 this holds for all ξ outside ≤ 2 values, hence by continuity
  for all ξ: every generator of ∂P passes through n₀ at distance (√3/2)D from 0, so ∂P is the nappe pointing at 0 of the
  circular cone with axis n₀0 (ξ ↦ ρ_ξ is a continuous injection of a circle into the circle of rays of that nappe, hence
  onto). By rotational symmetry ∂P ∩ S_D is the disjoint union of two circles: the near points Γ₁ and the far points Γ₂ of
  the generators. The connected curve n(C_c) ⊆ Γ₁ ⊔ Γ₂ lies in one of them, yet for all but ≤ 2 values of w the points n(w),
  n(τw) are the near and the far point of one generator. Contradiction.
So if X is orientable, every point of X is umbilic.

**Step 6 (under orientability an umbilic point is impossible; elementary, review 1).** Let c be umbilic: L(n) = ⟨n, v_c⟩I. For w ∈ C_c,
q_{n(w)} = (⟨n(w), v_c⟩ − 1)I is singular, hence 0, so n(C_c) lies in the circle S_D ∩ {⟨n, v_c⟩ = 1} of the 3-space N;
being an embedded circle, it is that whole round circle. Since |w − τw| = D = diam X, its diameter is D and τ is its antipodal
map. Take w ∈ C_c, w′ = τw, and the unit tangent γ′ of the round circle C_c at w: its acceleration is γ″ = 2(w′ − w)/D².
As w, w′ are partners, w′ − w ⊥ T_wX (Step 3 at the base point w), so ⟨w′ − w, II_w(γ′,γ′)⟩ = ⟨w′ − w, γ″⟩ = 2. But C_c and
C_{w′} meet only at w (third vertex of the partners c, w′) and are tangent there (Step 2, X orientable), so γ′ ∈ T_wC_{w′} and
Step 3 at w gives q^{(w)}_{w′−w}(γ′) = 0, i.e. ⟨w′ − w, II_w(γ′,γ′)⟩ = 1. Contradiction. Hence X is non-orientable. ∎

## Remarks
- Only (a)–(c), Euclidean maximality and C² smoothness are used; no spectral axiom beyond Theorem E(c).
- dim N = 3 = dim Sym(T) is used in Step 5: ambient dimension 5 is exactly the index-tight case of the (0,1,2) shape.

## T2: closed by Theorem P (thmP.md)
The second-order data at one point cannot exclude T2 (the cone argument of Step 5 needs dim Sym(T) = dim N), but Lemma C of
thmP.md (strict excess of partner spheres) shows that partner spheres of partners always meet transversally, so ℓ·ℓ = 1 and
v₂(X) ≠ 0. For a = 1 the same lemma reproves Theorem O in three lines.
