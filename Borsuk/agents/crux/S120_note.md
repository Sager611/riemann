# Theorem S120 — spherical sets at 120° with a triangle split; the bulge-free three-contact crux (agent crux)

Status: proof below (Lemma D3 new; Lemma Tri120 from agents/sph/notes/edgeplane.md, reviewed there); grid check dense3.py:
no three dense shadows on 6 grids incl. geometric grids down to 1e-7 (UNSAT); s120_test.py: 40 random sets (153–459 points,
~350 exact edges each), 0 monochromatic edges. Reviewer 1 (review/S120_review_1.md): D3 NO GAPS, S120 NO GAPS, corollary one
repairable overstatement in (a′) — fixed below.

## Setting
X ⊂ S³ ⊂ ℝ⁴ finite, ⟨x, y⟩ ≥ −½ for all x, y ∈ X (diametral angle 120°: on a sphere of radius R = 1/√3 this is diam ≤ 1).
G(X): x ~ y iff ⟨x, y⟩ = −½. A triangle of G is p, q, r with p + q + r = 0. W = span(p, q) ∋ r, Π = W⊥, x = x_W + π_x.
N(v) = neighbours of v; for v ∈ {p, q, r}: D_v = {π_y/|π_y| : y ∈ N(v) \ {p, q, r}} ⊂ S¹(Π).

## Lemma Tri120 (sph, reviewed): if some D_v misses a half-open quarter [α, α + 90°) of Π, then χ(G(X)) ≤ 5.
Facts used (sph's proof): (a) x_W ∈ T = conv(p, q, r) for all x ∈ X; (b) adjacent x, y ∉ W have ⟨π_x, π_y⟩ ≤ 0; (c) for
y ∈ N(p) \ {q, r}, y_W lies on the side [q, r] (and cyclically), so N(p) ∩ N(q) = {r} etc. Colouring (D_p misses Q₁): p ↦ 1,
q ↦ 3, colour 5 = {r} ∪ M, M = {y ∈ N(q) \ {p, r} : π_y ∈ Q₃}, every other x ↦ the half-open quarter of π_x.

## Lemma D3 (new): some D_v has a gap > 90°, i.e. misses a half-open quarter.
Parameters. For y ∈ N(p) \ {q, r}: y_W = (1 − τ)r + τq with τ ∈ (0, 1) (by (c); τ ∉ {0, 1} since |y_W| = 1 forces y ∈ {q, r}),
|π_y|² = 1 − |y_W|² = 3τ(1 − τ) > 0. Put σ_r(y) = √(τ/(1 − τ)) and σ_q(y) = 1/σ_r(y): σ_m(y) = √(τ_m/(1 − τ_m)) with τ_m the
distance parameter of y_W from the vertex m of its side. Cyclically for N(q) \ {p, r} (side [r, p]) and N(r) \ {p, q} (side [p, q]).
Compatibility. Let y ∈ N(p) \ {q, r}, z ∈ N(q) \ {p, r}; their sides share r; τ := τ_r(y), τ′ := τ_r(z). Then
⟨y_W, z_W⟩ + ½ = (3/2)(1 − τ)(1 − τ′) and ⟨π_y, π_z⟩ = 3√(ττ′(1 − τ)(1 − τ′)) cos φ (φ = ∠(π_y, π_z)), so ⟨y, z⟩ ≥ −½ gives
  cos φ ≥ −1/(2 σ_r(y) σ_r(z)).                                                                     (C)
The same holds for every pair of neighbours of two different contacts, with m = the common vertex of their sides.
(Check of the first identity: y_W = (1−τ)r + τq, z_W = (1−τ′)r + τ′p, |r|² = 1, ⟨r, q⟩ = ⟨r, p⟩ = ⟨p, q⟩ = −½ give
⟨y_W, z_W⟩ = 1 − (3/2)(τ + τ′) + (3/2)ττ′.)
Proof. Suppose all gaps of D_p, D_q, D_r are ≤ 90° (then all three are nonempty). Every direction of S¹(Π) is within 45° of
each D_v, so for any neighbour y of one contact and any other contact v there is a neighbour z of v with ∠(π_y, π_z) ≥ 135°;
(C) then gives σ_m(y) σ_m(z) ≤ 1/√2 (cos 135° = −1/√2), m the common vertex. Let
  s* = max{σ_r(y) : y ∈ N(p) \ {q, r}},  u* = min{σ_r(z) : z ∈ N(q) \ {p, r}},  v* = min{σ_p(x) : x ∈ N(r) \ {p, q}}.
(i) y attaining s*, z opposite (sides share r): s* σ_r(z) ≤ 1/√2, so s* ≤ 1/(√2 u*).
(ii) z attaining u*, x ∈ N(r) opposite (sides [r, p], [p, q] share p): σ_p(z) σ_p(x) ≤ 1/√2 with σ_p(z) = 1/u*, so u* ≥ √2 σ_p(x) ≥ √2 v*.
(iii) x attaining v*, y ∈ N(p) opposite (sides [p, q], [q, r] share q): σ_q(x) σ_q(y) ≤ 1/√2 with σ_q(x) = 1/v*, σ_q(y) = 1/σ_r(y),
so v* ≥ √2/σ_r(y) ≥ √2/s*.
Hence s* ≤ 1/(√2 u*) ≤ 1/(2 v*) ≤ s*/(2√2) < s*, a contradiction. ∎

## Theorem S120. Every finite X ⊂ S³ with all inner products ≥ −½ whose diameter graph contains a triangle has χ(G(X)) ≤ 5:
it splits into 5 parts of smaller diameter. (Lemma D3 + Lemma Tri120.)

## Corollary (three-contact crux, bulge-free). Let X ⊂ ℝ⁴ be finite, diam X = 1, with minimal ball B̄(o, 1/√3) and three
points p, q, r ∈ X, p + q + r = 3o, pairwise at distance 1 (the m = 3 crux at r = 1/3). If the projections of X to the contact
plane o + W lie in conv(p, q, r) — in particular if X ⊂ ∂B(o, 1/√3) — then X splits into 5 parts of diameter < 1.
Proof. Coordinates o = 0, w(x) = (μ, √2 b) as in PAIR.md (μ = barycentric coordinates of the W-projection, b = Π-component):
|x − y|² = ½|w(x) − w(y)|², |w| ≤ 1 on the ball, |x − p| = 1 ⇔ μ_p(x) = (|w(x)|² − 1)/2. With μ ≥ 0 (the hypothesis):
(c′) a neighbour y of p has μ_p(y) = 0 and |w(y)| = 1: it lies on the circumsphere over the side [q, r], so all neighbours of
contacts are spherical and Lemma D3 applies to them verbatim; (b′) adjacent x, y have ⟨w(x), w(y)⟩ = (|w|² + |w′|² − 2)/2 ≤ 0 and
⟨μ, μ′⟩ ≥ 0, so ⟨b(x), b(y)⟩ ≤ 0; (a′) a non-contact point x with b(x) = 0 has no neighbour: if x ~ y then
0 ≤ ⟨μ(x), μ(y)⟩ = ⟨w(x), w(y)⟩ ≤ 0 (since ν(x) = 0), so |w(x)| = |w(y)| = 1, hence |μ(x)|² = |w(x)|² = 1 and μ(x) ≥ 0 with
Σμ = 1 forces μ(x) = e_k, i.e. x is a contact — contradiction; such x gets any colour. Tri120's colouring then works word for word. ∎

## What remains for the crux (r = 1/3, m = 3)
- Bulge points (W-projection in the Reuleaux bulges of R_T, μ_k < 0, strictly inside the ball). They are never neighbours of
  the two contacts of their side, but can be neighbours of the opposite contact (the arcs of R_T) and form 'Reuleaux pairs'
  (⟨μ, μ′⟩ < 0) with points near that contact, which (b′) does not separate. Complete bodies always contain R_T.
- Compact sets need a margin (pairs at distance ≥ 1 − ε separated, closed classes); near the contacts the quarter of b is unstable.
- Lemma D3 has slack (factor 2√2), which is the room for both extensions.
