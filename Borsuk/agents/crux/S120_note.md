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


## Lemma Q (quarter separation with bulge points) — PROVED (fresh reviewer: NO GAPS, review/Q_R_review_1.md)
Setting: X admissible at the crux (finite, diam X ≤ 1, X ⊂ B̄(0, R), R² = 1/3, contacts p, q, r ∈ X a unit triangle centred at 0).
Notation: w(x) = (μ(x), ν(x)) as above, δ(x) := 1/3 − |x|² ≥ 0 (depth), so |w|² = 1 − 2δ; x ∈ B̄(v, 1) ⇔ μ_v(x) ≥ −δ(x)
(v a contact); x ~ y ⇔ |x − y| = 1 ⇔ ⟨w(x), w(y)⟩ = −δ(x) − δ(y) ⇔ ⟨ν(x), ν(y)⟩ = −δ(x) − δ(y) − ⟨μ(x), μ(y)⟩.
Bulge points: some μ_v(x) < 0 ('beyond the side opposite v').
(B1) At most one barycentric coordinate is negative: two negative ones force the third > 1, so |μ|² > 1 ≥ |w|².
(B2) If μ_q(x) = −d < 0 then μ_p(x) μ_r(x) ≥ d(2 + d); in particular μ_p, μ_r > 0 and μ_p, μ_r ≥ d(2 + d)/(1 + d) > d.
  Proof: d ≤ δ, so μ_p² + μ_r² + d² = |μ|² ≤ |w|² = 1 − 2δ ≤ 1 − 2d; with μ_p + μ_r = 1 + d this reads
  (1 + d)² − 2μ_pμ_r + d² ≤ 1 − 2d, i.e. μ_pμ_r ≥ 2d + d². Then μ_p, μ_r > 0, and μ_r ≥ d(2 + d)/μ_p ≥ d(2 + d)/(1 + d). ∎
(B3) Contact neighbours: y ~ p ⇔ μ_p(y) = −δ(y). N(p) ∩ N(q) = {r} (a common neighbour has μ_p = μ_q = −δ; by (B1) δ = 0, so
  μ_p = μ_q = 0 and |μ| = |w| = 1: y = r).
**Lemma Q.** If x ~ y and neither is a contact, then ⟨b(x), b(y)⟩ < 0.
Proof (ν = √2 b; write d_v(z) = −μ_v(z) when negative). (i) μ(x), μ(y) ≥ 0: ⟨ν, ν′⟩ = −δ − δ′ − ⟨μ, μ′⟩ ≤ 0, with equality
only if δ = δ′ = 0 and ⟨μ, μ′⟩ = 0, i.e. both spherical with disjoint supports, which forces a support of size 1 (a contact).
(ii) μ(x) ≥ 0, y beyond the side opposite p (μ_p(y) = −d_y, d_y ≤ δ_y): ⟨μ, μ′⟩ = −μ_p(x)d_y + μ_q(x)μ_q(y) + μ_r(x)μ_r(y), so
⟨ν, ν′⟩ ≤ −δ_x − d_y(1 − μ_p(x)) − μ_q(x)μ_q(y) − μ_r(x)μ_r(y) ≤ 0 (μ_p(x) ≤ |μ(x)| ≤ 1, μ_q(y), μ_r(y) > 0 by (B2)); equality
needs δ_x = 0 and μ_q(x) = μ_r(x) = 0, i.e. x = p. (iii) both beyond the side opposite p: ⟨μ, μ′⟩ = d_xd_y + Σ_{q,r} > 0, so
⟨ν, ν′⟩ < 0. (iv) x beyond the side opposite q, y beyond the side opposite p: with μ_p(x) = 1 + d_x − μ_r(x),
μ_q(y) = 1 + d_y − μ_r(y) and δ ≥ d: ⟨ν, ν′⟩ ≤ −d_x − d_y + μ_p(x)d_y + d_xμ_q(y) − μ_r(x)μ_r(y)
= 2d_xd_y − d_yμ_r(x) − d_xμ_r(y) − μ_r(x)μ_r(y) ≤ d_xd_y(2 − 2c − c²) < 0 with μ_r(x) ≥ c d_x, μ_r(y) ≥ c d_y, c > 1 (B2). ∎
Consequences: (a) a non-contact point with b = 0 is adjacent to no non-contact point, and to at most one contact (B3);
(b) any two non-contact points whose b-directions lie in one half-open quarter of Π are non-adjacent.

## Theorem R (reduction of the finite crux to cross edges) — PROVED (same reviewer: NO GAPS)
Let X be admissible at the crux. Suppose for some labelling (p, q, r) of the contacts, some rotation of the half-open quarters
Q_1..Q_4 of Π and some j ≠ j′, no edge joins M_p := N(p) ∩ {b ∈ Q_j} and M_q := N(q) ∩ {b ∈ Q_j′}. Then X splits into 5 parts
of diameter < 1. Colouring: p ∪ (Q_j-points \ M_p) ↦ j, q ∪ (Q_j′-points \ M_q) ↦ j′, the other two quarters ↦ their colours,
{r} ∪ M_p ∪ M_q ↦ 5, non-contact points with b = 0 ↦ a quarter colour different from j, j′.
Proof: classes j, j′: the contact's neighbours in its quarter were moved; quarter points are pairwise non-adjacent (Lemma Q(b)).
Class 5: M_p, M_q avoid N(r) by (B3); each is independent by Lemma Q(b); M_p–M_q by hypothesis. Points with b = 0: only
contact neighbours (Lemma Q(a)), none in their class. Finite: no edge inside a class ⇒ diameter < 1. ∎
- Theorem S120 / its corollary are the case M_p = ∅ (Lemma D3 supplies it when all contact neighbours are spherical).
- Open (Lemma X): does a cross-edge-free choice always exist when bulge neighbours make all three shadows dense? Numerically
  yes (tri_rule_test.py, j′ = j + 2 only: 1,880 sets incl. 960 with three dense shadows, 0 failures).
- Exact cross-edge identity (y ∈ N(p), z ∈ N(q); A := μ_r + δ, B := μ_q + δ for y and μ_p + δ for z; A + B = 1 + 3δ):
  |ν|² = 2(AB − 3δ(1 + δ)) and ⟨ν_y, ν_z⟩ = 3δ_yδ_z − A_yA_z (edge), ≥ 3δ_yδ_z − A_yA_z (any pair of X). Spherical: κ = 1/(2σσ′).
- Blocking count: for a fixed labelling the choices (rotation, j, j′) have measure 3 × 360°; a cross edge with b-angle φ blocks
  φ − 90° (opposite quarters) + 180° − φ (one adjacent type) ≤ 90° of it, so ≤ 11 cross edges between N(p) and N(q) never block.

## What remains for the crux (r = 1/3, m = 3)
- Bulge points (W-projection in the Reuleaux bulges of R_T, μ_k < 0, strictly inside the ball). They are never neighbours of
  the two contacts of their side, but can be neighbours of the opposite contact (the arcs of R_T) and form 'Reuleaux pairs'
  (⟨μ, μ′⟩ < 0) with points near that contact, which (b′) does not separate. Complete bodies always contain R_T.
- Compact sets need a margin (pairs at distance ≥ 1 − ε separated, closed classes); near the contacts the quarter of b is unstable.
- Lemma D3 has slack (factor 2√2), which is the room for both extensions.

## Proposition D3E (shallow bulges) — PROVED (fresh reviewer NO GAPS, review/D3E_review_1.md)
Setting as in Lemma Q. For a contact v with other contacts i, j and y ∈ N(v) \ {p, q, r} with b(y) ≠ 0 put A^i(y) := μ_i(y) + δ(y),
A^j(y) := μ_j(y) + δ(y), κ_i(y) := A^i(y)/|b(y)|, and the bulge excess E(y) := A^i(y)A^j(y)/|b(y)|² = κ_i(y)κ_j(y).
Identities (y ∈ N(p), z ∈ N(q) non-contacts; μ(y) = (−δ_y, A^q_y − δ_y, A^r_y − δ_y), μ(z) = (A^p_z − δ_z, −δ_z, A^r_z − δ_z),
A^q_y + A^r_y = 1 + 3δ_y because Σμ = 1):
(I1) |b(y)|² = A^q_yA^r_y − 3δ_y(1 + δ_y): |ν|² = |w|² − |μ|² = 1 − 2δ − δ² − (A^q − δ)² − (A^r − δ)² = 2A^qA^r − 6δ − 6δ².
(I2) ⟨μ(y), μ(z)⟩ = A^r_yA^r_z − δ_y − δ_z − 3δ_yδ_z (expand and use A^q_y + A^r_y = 1 + 3δ_y, A^p_z + A^r_z = 1 + 3δ_z); with
     |y − z|² = 1 − δ_y − δ_z − ⟨w(y), w(z)⟩ ≤ 1 this gives 2⟨b(y), b(z)⟩ = ⟨ν_y, ν_z⟩ ≥ 3δ_yδ_z − A^r_yA^r_z (equality iff y ~ z).
A^q_y, A^r_y > 0 (bulge points: (B2); spherical points: μ_q, μ_r ≥ 0 and a zero would make y a contact), so E(y) ≥ 1 by (I1),
E = 1 exactly for spherical points. Compatibility (C′): for φ = ∠(b(y), b(z)),  −cos φ ≤ (A^r_yA^r_z − 3δ_yδ_z)/(2|b_y||b_z|) ≤ κ_r(y)κ_r(z)/2.
The same holds cyclically, with r replaced by the common vertex of the two sides.
**Proposition D3E.** Let S_p ⊂ N(p), S_q ⊂ N(q), S_r ⊂ N(r) be sets of non-contact points with b ≠ 0 such that
E(y)E(z)E(x) < 2√2 for all y ∈ S_p, z ∈ S_q, x ∈ S_r. Then the b-direction set of some S_v misses a half-open quarter of Π.
Proof. If some S_v is empty we are done. Otherwise assume all three direction sets meet every half-open quarter; then every
direction is within 45° of each of them, so every point of one S_v has a point of any other S_{v′} at b-angle ≥ 135°, and (C′)
gives √2 ≤ −2cos φ ≤ κ κ′ (κ w.r.t. the common vertex). Let m := min_{S_p} κ_r, attained at y₀. (i) Some z ∈ S_q is at angle
≥ 135° from y₀: κ_r(y₀)κ_r(z) ≥ √2, so M_q := max_{S_q} κ_r ≥ √2/m; let z₀ attain M_q. (ii) Some x ∈ S_r is at angle ≥ 135°
from z₀ (common vertex p): κ_p(z₀)κ_p(x) ≥ √2 with κ_p(z₀) = E(z₀)/M_q, so M_r := max_{S_r} κ_p ≥ √2M_q/E(z₀); let x₀ attain
M_r. (iii) Some y ∈ S_p is at angle ≥ 135° from x₀ (common vertex q): κ_q(x₀)κ_q(y) ≥ √2 with κ_q(x₀) = E(x₀)/M_r, so
κ_q(y) ≥ √2M_r/E(x₀) and κ_r(y) = E(y)/κ_q(y) ≤ E(y)E(x₀)/(√2M_r). Hence m ≤ κ_r(y) ≤ E(y)E(x₀)/(√2M_r) ≤
E(y)E(x₀)E(z₀)/(2M_q) ≤ E(y)E(x₀)E(z₀)·m/(2√2) < m, a contradiction. ∎ (Spherical points: E ≡ 1, this is Lemma D3.)
**Corollary D3E′.** If every non-contact neighbour y of a contact with b(y) ≠ 0 has E(y) < √2 (3δ(1 + δ) < (1 − 2^{−1/2})A^iA^j,
'shallow'), then X splits into 5 parts of diameter < 1: take S_v = all such neighbours (b ≠ 0; quarters only concern nonzero b); the
direction set D_p of S_p misses some Q_j (after relabelling), so M_p = ∅ in Theorem R. ∎
Numerics (canon_test.py; 791 random/adversarial sets incl. sets with E up to 333): some contact's shallow shadow (E < √2) always
misses a quarter (as D3E proves), and TRI2 with that contact as p and that quarter as Q_j always has a valid partner q, j′, even
when deep neighbours of p (E ≥ √2) lie in Q_j (sets_201–204: always). Their cross edges go to neighbours of q near p
(A^p_z ≈ 0.5–0.99). Open (Lemma X′): this canonical choice always works.
