# N5END proofs (agent a research track): statements and full proofs of the proved items of N5END.md

Setting. n ≥ 4. ℝⁿ = W ⊕ Π, W = span(p₀, p₁, p₂) where p₀, p₁, p₂ is a unit equilateral triangle centred at 0
(|p_i|² = 1/3, |p_i − p_j| = 1, p₀ + p₁ + p₂ = 0), Π = W^⊥ ≅ ℝ^{n−2}; x = (w, b). R² = 1/3.
Ω₃ = B̄(0, R) ∩ ⋂_i B̄(p_i, 1). Admissible set: X ⊂ Ω₃ with p₀, p₁, p₂ ∈ X and diam X ≤ 1 (then diam X = 1 and B̄(0, R) is
the smallest enclosing ball, since 0 is a positive combination of the contacts). A rule with margin T (< 1): every finite
admissible X has a partition into at most n + 1 parts each of diameter < T. Uniform margins on the two sides are equivalent:
a finite strict margin T gives every compact admissible set a cover by n + 1 closed parts of diameter ≤ T (compactness argument
of P5(b)); conversely a uniform compact bound T' < 1 gives the finite strict margin (1 + T')/2 (not necessarily T').

## P1 (W-projection). For x ∈ Ω₃, w lies in the Reuleaux triangle ρ = ⋂_i B̄_W(p_i, 1) ⊂ W.
Proof. |w − p_i|² = |x − p_i|² − |b|² ≤ 1. ∎

## P2 (no point far from all contacts). Let t ≥ 0. If x ∈ B̄(0, R) and |x − p_i| ≥ t for i = 0, 1, 2, then t² ≤ 2/3.
Proof. |x − p_i|² = |x|² + 1/3 − 2⟨x, p_i⟩; summing over i and using Σ p_i = 0: 3|x|² + 1 ≥ 3t², so t² ≤ |x|² + 1/3 ≤ 2/3. ∎
Corollary (K₇). Let d₁..d₄ ∈ Π be the vertices of a regular tetrahedron centred at 0 (Σ_j d_j = 0) with |d_j| = R (n ≥ 5).
Then X = {p_i} ∪ {d_j} is admissible and its 21 squared distances are 1 (3 contact pairs), |p_i − d_j|² = 2/3 (12 pairs) and
|d_j − d_k|² = 2R²(1 + 1/3) = 8/9 (6 pairs), all in [2/3, 1].
So every (n+1)-colouring with n + 1 = 6 (n = 5) has a monochromatic pair at distance ≥ √(2/3): T*₅ ≥ √(2/3). ∎

## P3 (Lemma Q in every dimension). crux/S120_note.md Lemma Q: if x, y ∈ X are at distance exactly 1 and neither is a contact,
then ⟨b(x), b(y)⟩ < 0. With the scaled coordinates z(x) = (μ(x), √2 b(x)) (μ = barycentric coordinates of the W-projection
w.r.t. the contacts, δ = 1/3 − |x|²) its proof uses only the edge identity |x − y|² = 1 − δ_x − δ_y − ⟨z(x), z(y)⟩, the bounds
μ_i ≥ −δ and the barycentric bounds in W; its four cases concern only the signs of the barycentric coordinates. No step uses
dim Π = 2 (only the later quarter colouring does), so it holds verbatim for all n ≥ 3 (review 1).

## P4 (non-obtuse classes). S² (unit sphere of Π = ℝ³) is not a union of 6 sets each with pairwise non-negative inner
products. Proof 1: such a set has geodesic diameter ≤ π/2, hence (spherical isodiametric inequality: Schmidt; Böröczky–
Sagmeister arXiv:2207.03043, Thm 1.2) area ≤ that of a cap of radius π/4: 2π(1 − cos π/4) = 1.8403; 6 · 1.8403 = 11.04 < 4π.
(Measurability: replace each set by its closure; pairwise inner products stay ≥ 0.) Proof 2 (finite, exact): the 290 primitive
integer vectors of [−3, 3]³ \ {0} with edges ⟨u, v⟩ < 0 form a graph that is not 6-colourable (SAT; acute_cover.py). ∎
(Six caps of radius π/4 have total area ≤ 12π(1 − 1/√2) = 11.0418 < 4π even if they overlap.)
Consequence. A rule that colours non-contact points of an admissible X by classes of Π-directions inside which Lemma Q forbids
unit pairs (n = 4: four half-open quarters, crux Theorem R / S120) needs ≥ 7 such direction classes when n = 5; with colours
reserved for the contacts' special points (as Theorem R reserves colour 5) this exceeds 6. (In n = 4 the count is 4 + 1 = 5.)
This is a lower bound for direction-class rules only, not for unrestricted colourings.

## P5 (contact-star barrier). For n ≥ 4 let Σ₀ = {x : |x|² = 1/3, ⟨x, p₀⟩ = −1/6}. Then:
(a) Σ₀ = −p₀/2 + ½ S where S is the unit sphere of p₀^⊥ (dimension n − 2); p₁, p₂ ∈ Σ₀; X₀ := {p₀} ∪ Σ₀ is admissible and
    |x − p₀| = 1 for all x ∈ Σ₀.
(b) Every rule with margin T < 1 (every finite admissible set has an (n+1)-colouring with all monochromatic pairs < T)
    satisfies n · σ_{n−2}(arcsin T) ≥ 1, where σ_d(ρ) is the normalised measure of a geodesic cap of radius ρ in S^d. Hence
    T ≥ m_n: m₄ = 0.8660254 (= sin 60°), m₅ = 0.8706733, m₆ = 0.8763351, m₇ = 0.8819737, m₈ = 0.8872739.
Proof (review 1 repairs applied). (a) For u ∈ S: |−p₀/2 + u/2|² = 1/12 + 1/4 = 1/3 and ⟨−p₀/2 + u/2, p₀⟩ = −1/6; conversely x ∈ Σ₀ gives u := 2x + p₀ with
⟨u, p₀⟩ = 0 and |u|² = 4|x|² + 4⟨x, p₀⟩ + 1/3 = 4/3 − 2/3 + 1/3 = 1. u = p₁ − p₂ gives x = p₁ (as p₀ + p₁ + p₂ = 0), likewise p₂.
|x − p₀|² = |x|² + 1/3 − 2⟨x, p₀⟩ = 1/3 + 1/3 + 1/3 = 1. Pairs in Σ₀: |x − y| = |u − v|/2 ≤ 1. Points of Σ₀ lie in B̄(0, R) and
are within 1 of p₁, p₂ (they are in Σ₀ and Σ₀ has diameter 1) — so X₀ ⊂ Ω₃ ∪ {p₀}, diam X₀ = 1: admissible.
(b) From finite subsets to X₀ (compactness of the colouring space): consider (n+1)-colourings of X₀ in which no two points at
distance ≥ T share a colour; every finite set of these constraints is satisfiable (a finite subset of X₀ plus the contacts is
admissible), so by compactness of {1..n+1}^{X₀} (Tychonoff) a colouring of all of X₀ exists. Its classes have diameter ≤ T and so
do their closures, which form a closed cover of X₀ (not necessarily a partition). The class of p₀ contains no point of Σ₀ (at
distance 1 ≥ T), so Σ₀ is covered by the closures of the other n classes (a point of Σ₀ in the closure of p₀'s class would be a
limit of points of that class, at distance → 1 > T from p₀ — impossible), n closed sets of Euclidean diameter ≤ T. For
x = −p₀/2 + u/2, y = −p₀/2 + v/2 with geodesic angle φ = ∠(u, v), |x − y| = sin(φ/2), so each set has geodesic diameter
≤ 2 arcsin T in S. By the spherical isodiametric inequality its measure is ≤ σ_{n−2}(arcsin T); n of them cover S:
n σ_{n−2}(arcsin T) ≥ 1. The numbers: σ₂(ρ) = (1 − cos ρ)/2 (ρ = 60°);
σ₃(ρ) = (ρ − sin ρ cos ρ)/π (ρ − sin ρ cos ρ = π/5 at ρ ≈ 60.54°); σ₄(ρ) = (2 − 3 cos ρ + cos³ρ)/4 (cos ρ = 0.4817020);
σ₅: ∫₀^ρ sin⁴ = (3π/8)/7; σ₆: cos ρ − (2/3)cos³ρ + cos⁵ρ/5 = 0.4 at cos ρ = 0.4612429 (values checked by review 1). ∎
Remark. m_n → 1 (a cap of measure 1/n in S^{n−2} has radius → π/2). The regular-simplex Voronoi partition of S into n parts has
geodesic diameter θ_{n−1} (LOW.md Theorem LR in dimension n − 1), giving the upper value sin(θ_{n−1}/2) = √((1 + c_{n−1})/2) =
0.9129 (n = 5) for what the star alone can force.

## P6 (frames are WLOG). For compact X with diam X ≤ 1 containing the contacts (b = 0), let h(u) = max_{x∈X} ⟨b(x), u⟩ (u ∈ Π
unit), so h(u) ≥ 0 and h(u) + h(−u) ≤ 1. (F) Choosing the signs of an orthonormal basis e₃..e_n of Π gives x_j ≤ ½ for all j.
(F2, n = 5) f(u) = h(u) − h(−u) is continuous and odd on the unit sphere of Π; on every great circle it has a zero (intermediate
value theorem on a half circle). Take e₃ with f(e₃) = 0, then e₄ ⊥ e₃ with f(e₄) = 0 on the great circle e₃^⊥, then e₅ with
h(e₅) ≤ ½: X ⊂ {|x₃| ≤ ½, |x₄| ≤ ½, x₅ ≤ ½}. A rotation/reflection of Π fixes W pointwise and maps Ω₃ to itself, so a rule
on the framed body Ω₃^{F2} applied after this normalisation is a rule for all admissible sets. ∎
Scope of a band barrier. If a finite S ⊂ Ω₃^{F2} (S itself need not be admissible) has a band graph G[t, 1] that is not
6-colourable, then no partition of Ω₃^{F2} (hence none of Ω₃ ⊇ Ω₃^{F2}) into 6 classes keeps every class free of pairs at
distance in [t, 1]; each monochromatic band pair x, y gives the admissible witness {p₀, p₁, p₂, x, y}. So no fixed (contacts-
only) partition of Ω₃ is a rule with margin < t, and neither is a fixed partition of Ω₃^{F2} applied without moving sets that
already lie in the slab body Ω₃^{F2} ('already framed' = contained in the slab, not necessarily balanced). The barrier does not
obstruct set-dependent re-orientation or set-dependent colourings.
Certified consequence (band_cert5.py + band_check5.py, kissat + drat-trim): no partition of Ω₃^{F} or of Ω₃^{F2} into 6 classes
avoids the band [0.899994, 1] inside classes (179 / 188 exact points; contacts in ℚ(√3), other points rational).
