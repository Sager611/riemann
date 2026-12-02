# Theorem P: index-tight depth-3 structures are projective planes in shape (agent eqtop, 2026-12-02)

Supersedes the case analysis of thmO.md (kept as an independent proof of the a = 1 case) and closes template T2.

## Hypotheses (all hold for an index-tight GSS of shape (0, a, b), schema.md §2; G1, G2, depth-2 structure of R(x))
X ⊂ ℝ^d is a closed connected C² submanifold of dimension b ≥ 1, D = diam X, R(x) = {y ∈ X : |x − y| = D}.
- (H1) Each R(x) is a closed C² submanifold of dimension a ≥ 1, varying C¹ with x (incidence C¹, projections C¹ bundles).
- (H2) For y ∈ R(x), R(x) ∩ R(y) is one point τ_x(y); τ_x: R(x) → R(x) is a C¹ free involution.
- (H3) d = a + b + 2 (index tightness: i = 1 + b + (1 + a)).
For a GSS, (H1) is (G1)–(G2) with n₂ = a, n₃ = b; (H2) is the depth-2 structure of R(x) (its incidence is the graph of τ_x,
a C¹ submanifold with C¹ bundle projections whose fibres are points); (H3) is index tightness. X is connected: any x, y
have a common partner z (Theorem E(c)), and x, y ∈ R(z), which is connected by Lemma S (whose proof does not use
connectedness of X).
"Partners" = pairs at distance D. Every triangle {c, w, w'} (pairwise partners) arises as w ∈ R(c), w' = τ_c(w);
then R(c) ∩ R(w) = {w'}, R(w) ∩ R(w') = {c}, τ_w(c) = w' (apply (H2) to the pairs (c,w), (w,c), (w,w')).

## Lemma A (first order)
If x, y are partners then y − x ⊥ T_xX and y − x ⊥ T_yX. (x maximises |· − y| on X, and symmetrically.)

## Lemma B (normal position)
Let N_c = (T_cX)^⊥ (dimension d − b = a + 2). Then R(c) ⊂ c + N_c, R(c) ⊂ S(c, D), and for w ∈ R(c), w' = τ_c(w):
  T_wR(c) = T_{w'}R(c) = N_c ∩ {w − c, w' − c}^⊥ =: V.
*Proof.* R(c) − c ⊂ N_c by Lemma A, so T_wR(c) ⊂ N_c; T_wR(c) ⊥ w − c (sphere) and ⊥ w' − w (Lemma A for the partners w, w').
w − c, w' − c are independent (equilateral triangle), so the right side has dimension (a + 2) − 2 = a = dim T_wR(c). Same
at w'. ∎

## Lemma S (partner sets are spheres)
Each R(c) is homeomorphic to S^a. *Proof (review 2026-12-02).* Put L = (R(c) − c)/D, a compact a-manifold in the unit
sphere of N_c (dimension a + 2). All chords of L are ≤ 1, so z·z′ ≥ ½ on L. For p ∈ L with partner p′ = τ_c(p), the linear
form φ(z) = (p′ − p/2)·z = (p′·z − ½) + (1 − p·z)/2 is ≥ 0 on L and vanishes only at z = p (p′·z = ½ forces z = τ_c(p′) = p).
Project gnomonically from 0 onto the affine plane {y·q = 1} (q ∈ L; z·q ≥ ½ > 0 on L): φ stays ≥ 0 and vanishes only at the
image of p, so every image point is an exposed point of the convex hull C of the image. C is (a+1)-dimensional (a closed
a-manifold does not embed in ℝ^a), its boundary is an a-sphere, and the image of L is open in it (invariance of domain) and
closed, hence equal to it. ∎

## Lemma C (strict excess)
Fix c, L = R(c), τ = τ_c, w ∈ L, w' = τw, V as in Lemma B (so dτ_w: V → V). Define on V
  β_w(g, h) := −⟨dτ_w g, h⟩.
Then β_w is symmetric and **positive definite**, and β_w(g, g) = ⟨w' − w, II^X_w(g, g)⟩ − |g|² for g ∈ V.
*Proof.* F(x, y) = |x − y|² on L × L is C² with maximum D² attained exactly on the graph Γ of τ (for x ∈ L the points of L at
distance D are R(x) ∩ R(c) = {τx}). Let H be the Hessian of F at (w, w') (a critical point). For a C¹ curve in Γ through
(w, w'), F ≡ D², and the second-order Taylor expansion of F in a chart gives H(v, v) = 0 for v ∈ TΓ; as H ≤ 0, TΓ ⊂ ker H.
For C² curves x(t) ⊂ L through w (x′(0) = g) and y(t) ⊂ L through w′ (y′(0) = g′),
(F(x,y))″(0) = 2|g − g′|² + 2⟨w − w′, x″(0) − y″(0)⟩. Since w − w′ is normal to X at w and at w′ (Lemma A),
⟨w − w′, x″(0)⟩ = −P(g) with P(g) := ⟨w′ − w, II^X_w(g,g)⟩, and −⟨w − w′, y″(0)⟩ = −Q(g′) with Q(g′) := ⟨w − w′, II^X_{w′}(g′,g′)⟩.
So H((g,g′),(h,h′)) = 2⟨g − g′, h − h′⟩ − 2P(g,h) − 2Q(g′,h′). From (g, dτ_w g) ∈ ker H and h′ = 0:
P(g,h) = ⟨g,h⟩ − ⟨dτ_w g, h⟩, so β_w(g,h) = P(g,h) − ⟨g,h⟩ is symmetric; H((g,0),(g,0)) = −2β_w(g,g) ≤ 0 gives β_w ⪰ 0.
The same argument at w′ (roles exchanged) shows that β_{w′}(g′,h′) = −⟨dτ_{w′} g′, h′⟩ is symmetric and ⪰ 0 on V.
Thus M := −dτ_w and M′ := −dτ_{w′} are self-adjoint positive semidefinite operators on V, and M′M = dτ_{w′}dτ_w = d(τ∘τ)_w = id.
Hence M is invertible, so M (i.e. β_w) is positive definite. ∎

## Theorem P
Under (H1)–(H3): for every triangle {c, w, w'}, T_cR(w) ∩ T_cR(w') = 0. Consequently
- (i) b ≥ 2a; with Lemma 2(iii) of schema.md (b ≤ 2a; it uses the common-partner property of Theorem E(c), i.e. axiom
  (G5), not assumed in (H1)–(H3)) an index-tight depth-3 GSS has shape **(0, a, 2a)**;
- (ii) if b = 2a, R(w) and R(w') meet exactly at c and transversally, so the class ℓ = [R(x)] ∈ H_a(X; F₂) has ℓ·ℓ = 1, i.e.
  u = PD(ℓ) ∈ H^a(X; F₂) satisfies u² ≠ 0.
*Proof.* R(w) contains c and w′ with τ_w(c) = w′. Lemma C for L = R(w) at the point c gives
⟨w′ − c, II^X_c(g,g)⟩ − |g|² > 0 for 0 ≠ g ∈ T_cR(w). But R(w′) ∋ c and f(v) = |v − w′|² is maximal (= D²) at c on X and
constant along R(w′); a C¹ curve in R(w′) through c with velocity g and the second-order expansion of f in a chart give
⟨w′ − c, II^X_c(g,g)⟩ − |g|² = 0 for g ∈ T_cR(w′). A nonzero g in both tangent spaces is impossible. (i): two a-dimensional
subspaces of the b-dimensional T_cX meeting only in 0 need b ≥ 2a. (ii): all R(x) are homologous (continuity), and two of them
meeting transversally in exactly one point have mod-2 intersection number 1. ∎

## Consequences
- **Shapes.** Index-tight depth-3 GSS with n₂ = a ≥ 1 have shape (0, a, 2a), d = 3a + 2 (solutions of b = 2a; candidates,
  not existence; the all-zero shape (0,0,0) is the separate simplex type).
  **Index-tight GSS of shapes (0,2,3), (0,3,4), (0,3,5), (0,4,5), (0,4,6), … cannot occur.** In ℝ⁵–ℝ⁸ the only index-tight
  depth-3 shapes are (0,1,2) and (0,2,4), the shapes of ℝP² and ℂP².
- **Odd a ≥ 3 is impossible (review 2026-12-02).** R(x) ≅ S^a (Lemma S) is simply connected, so its normal bundle ν (rank a)
  is orientable; for odd rank, fibrewise negation gives e(ν) = −e(ν), so e(ν) = 0 in H^a(S^a; ℤ) = ℤ and ℓ·ℓ = 0 mod 2,
  contradicting (ii). For even a, ℓ·ℓ = e(ν) mod 2 must be odd; a rank-a bundle over S^a with odd Euler number exists only
  for a ∈ {2, 4, 8} [literature: Adams' Hopf-invariant-one theorem, via Milnor–Stasheff; not re-checked]. So index-tight
  depth-3 GSS can only have a ∈ {1, 2, 4, 8}: X of dimension b = 2a ∈ {2, 4, 8, 16} in ambient ℝ^d, d ∈ {5, 8, 14, 26} — the
  dimensions and projector ambients of ℝP², ℂP², ℍP², 𝕆P² (not needed for d ≤ 8).
- **T1 (orientable (0,1,2), ℝ⁵):** u² ≠ 0 with u ∈ H¹ forces X non-orientable. (Theorem O again, in three lines.)
- **T2 ((0,2,4) with v₂ = 0, ℝ⁸):** u² = v₂u ≠ 0 forces v₂(X) ≠ 0. **T2 cannot occur.**
- **Degree rule satisfiable (mod 2 throughout).** (0,1,2): u ∈ H¹(X;F₂) = [X, ℝP^∞]; cellular approximation puts the
  classifying map into ℝP², and ⟨(f*ā)², [X]₂⟩ = ⟨u², [X]₂⟩ = 1 (ā the mod-2 generator). (0,2,4): R(x) ≅ S² (Lemma S), so its
  normal bundle is orientable (H¹(S²;F₂) = 0) and its integral Thom class pulls back to an integral lift ũ of u; the map
  X → ℂP^∞ classifying ũ deforms into the 4-skeleton ℂP², and ⟨(f*c̄)², [X]₂⟩ = ⟨u², [X]₂⟩ = 1. In both cases f has mod-2
  degree one. The forced complexes are these spaces (certified, manifold_check.py): |ℝP²₆| is a closed surface with
  H₁ = ℤ/2, hence ℝP²; |ℂP²₉| is a closed PL 4-manifold (every vertex link reduced to ∂Δ⁴ by replayed bistellar moves)
  containing the full 2-skeleton of Δ⁸ (simply connected) with H_*(;ℤ) = ℤ, 0, ℤ, 0, ℤ, hence homotopy equivalent to ℂP²
  (intersection form ⟨±1⟩; Whitehead–Milnor classification [classical]). Composing with these identifications gives
  f: X → |K| with f_*[X]₂ = Σ facets.
- The proof uses (H3): Lemma B needs dim N_c = a + 2.
