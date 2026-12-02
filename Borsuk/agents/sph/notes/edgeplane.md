# Edge-plane colouring of spherical diameter graphs (agent sph, 2026-12-01)

Status: **proved** — Theorem A reviewed (reviewer 2026-12-01 22:38 UTC: CORRECT WITH MINOR FIXES, fixes applied); Theorem B reviewed with statement and full proof inline (fresh reviewer 2026-12-01 23:04 UTC: CORRECT WITH MINOR FIXES — endpoint stated as arccos t₁, Lemma 9 tangent identity restricted; both applied; no substantive gap). (Pen-and-paper proof below; numerical sanity check `code/edgeplane.py`, `code/edge_scan.py`, `code/pool_scan.py`: 0 improper colourings on ~10⁴ directed edges of generated, ssd and H4-orbit sets).

## Setting
X ⊂ S³ ⊂ ℝ⁴ finite (unit vectors; rescaling a set on a sphere of radius R changes nothing), t := min_{x≠y∈X} ⟨x,y⟩ = cos θ with θ ∈ (90°, 180°), i.e. t ∈ (−1, 0). G = G(X): x ~ y iff ⟨x,y⟩ = t (the diameter graph). N(v) = neighbours of v.

For an edge p ~ q put W = span(p, q), Π = W^⊥ (a 2-plane), x = x_W + π_x (orthogonal splitting), m = (p+q)/|p+q|, h₀ = ⟨p,m⟩ = cos(θ/2) = √((1+t)/2), and
  B5 = B5(p,q) = {x ∈ X : ⟨x, m⟩ > h₀}   (X inside the open cap of angular radius θ/2 around m).

## Lemma 1 (cap)
B5 is independent; p, q ∉ B5; N(p) ∩ B5 = N(q) ∩ B5 = ∅.
Proof. Two points of the open cap are at angle < θ/2 + θ/2 = θ. ⟨p,m⟩ = h₀. For y ∈ N(p): ⟨y,m⟩ = (t + ⟨y,q⟩)/√(2+2t) ≤ (1+t)/√(2+2t) = h₀. ∎

## Lemma 2 (projection)
If x, y ∈ X \ B5 and ⟨x, y⟩ = t, then ⟨π_x, π_y⟩ ≤ 0.
Proof. Write x_W = α p + β q. The conditions ⟨x,p⟩ ≥ t, ⟨x,q⟩ ≥ t, ⟨x, p+q⟩ ≤ 1 + t (i.e. x ∉ B5) read
  α + tβ ≥ t,   tα + β ≥ t,   α + β ≤ 1,
whose solution set is the triangle with vertices p = (1,0), q = (0,1), c₀ = (t/(1+t))(p+q) (each vertex lies on two of the three lines; the three normals (1,t), (t,1), (−1,−1) are positively dependent, so the region is bounded). The bilinear form ⟨·,·⟩ on this triangle × triangle attains its minimum at a pair of vertices: ⟨p,p⟩ = ⟨q,q⟩ = 1, ⟨p,q⟩ = ⟨p,c₀⟩ = ⟨q,c₀⟩ = t, ⟨c₀,c₀⟩ = 2t²/(1+t) > 0. Hence ⟨x_W, y_W⟩ ≥ t and ⟨π_x, π_y⟩ = ⟨x,y⟩ − ⟨x_W,y_W⟩ ≤ 0. ∎
(In the lift of Lemma L, notes/p20_nonobtuse.md, B5 is exactly the set where the lifted vector has a negative component along the unit vector f ∈ span(p̃, q̃, e₅) ⟂ p̃, q̃; Lemma 2 is then the one-line computation of Lemma N′.)

## Lemma 3 (special points)
If t > −1/2 (θ < 120°), then X ∩ W ⊆ B5 ∪ {p, q}; in particular π_x ≠ 0 for every x ∈ X \ (B5 ∪ {p,q}).
Proof. A point x ∈ X ∩ W \ B5 is a unit vector in the triangle conv(p, q, c₀) of Lemma 2. For t > −1/2, |c₀|² = 2t²/(1+t) < 1, so the triangle lies in the closed unit disc and meets the unit circle only in p and q (strict convexity of the disc). ∎

## Lemma 4 (colouring)
Let q ~ p and suppose (a) π_x ≠ 0 for all x ∈ X \ (B5 ∪ {p,q}), and (b) there is ν ∈ Π \ {0} with ⟨π_y, ν⟩ ≥ 0 for every y ∈ N(q) \ {p}. Then χ(G) ≤ 5. (More generally (b′): some half-open quarter Q ⊂ Π of directions contains the direction of no π_y, y ∈ N(q) \ {p}; take Q_1 = Q.)
Proof. Colour 5: B5 ∪ {p} (independent by Lemma 1). Every other x ≠ q gets the index k ∈ {1,2,3,4} of the half-open quarter Q_k = [φ₀ + (k−1)·90°, φ₀ + k·90°) of Π containing the direction of π_x (≠ 0 by (a)), where φ₀ is chosen so that Q_1 = [arg(−ν) − 45°, arg(−ν) + 45°); q gets colour 1.
- Two vertices with the same quarter colour, neither q: their projections are nonzero at angle < 90°, so ⟨π_x, π_y⟩ > 0 and they are not adjacent (Lemma 2).
- q: its neighbours are p (colour 5) and y ∈ N(q) \ {p}, which are not in B5 (Lemma 1), so they carry quarter colours, and ⟨π_y, ν⟩ ≥ 0 puts π_y outside Q_1 ⊂ {⟨·,ν⟩ < 0}. ∎

## Lemma 5 (top neighbour)
For q ∈ X with N(q) ≠ ∅ put v_y = (y − tq)/sin θ (unit vectors in q^⊥, one per y ∈ N(q)). If all v_y lie in a closed hemisphere {⟨v, e⟩ ≤ 0} of the unit sphere of q^⊥ (e ∈ q^⊥ unit), take p ∈ N(q) maximising ⟨v_p, e⟩ =: κ (≤ 0) and ν = e − κ v_p. Then ν ∈ Π_{pq} and ⟨π_y, ν⟩ ≤ 0 for all y ∈ N(q) (so (b) of Lemma 4 holds with −ν, provided ν ≠ 0).
Proof. ν ⟂ q (e, v_p ∈ q^⊥) and ⟨ν, v_p⟩ = κ − κ = 0, hence ν ⟂ p = tq + sinθ v_p, so ν ∈ Π. For y ∈ N(q): ⟨π_y, ν⟩ = ⟨y, ν⟩ = sinθ ⟨v_y, ν⟩ = sinθ (⟨v_y, e⟩ − κ⟨v_y, v_p⟩) ≤ sinθ (κ − κ⟨v_y,v_p⟩) = sinθ · κ(1 − ⟨v_y, v_p⟩) ≤ 0. If ν = 0 then v_p = −e, so κ = −1 is the maximum and N(q) = {p}; then (b) holds trivially. ∎

## Lemma 6 (neighbour directions)
Notation: for q ∈ X and y ∈ N(q), v_y := (y − tq)/√(1 − t²), a unit vector in q^⊥.
For y, y' ∈ N(q): ⟨v_y, v_y'⟩ = (⟨y,y'⟩ − t²)/(1 − t²) ≥ t/(1+t). If t > −1/4 the v_y lie in an open hemisphere; if t = −1/4 and they do not lie in a closed hemisphere, then q has four neighbours forming with q a K₅ (regular simplex).
Proof. Expand. A finite set of directions lies in an open hemisphere iff 0 ∉ its convex hull (strict separation). If 0 ∈ conv{v_y}, Carathéodory gives 0 = Σ λ_i v_i over at most 4 points, so 0 = Σλ_i² + Σ_{i≠j} λ_iλ_j⟨v_i,v_j⟩ ≥ Σλ_i² + μ(1 − Σλ_i²) with μ the least inner product; Σλ_i² ≥ 1/4 forces μ ≤ −1/3 < t/(1+t) for t > −1/4. At t = −1/4 (μ ≥ −1/3), with S = Σλ_i²: 0 ≥ (4/3)S − 1/3 ≥ 0, so exactly four weights, all 1/4, and every pair of the four has inner product −1/3, i.e. four neighbours of q pairwise at inner product t. ∎

## Theorem A
Every finite X ⊂ S³ with diametral angle θ ∈ (90°, arccos(−1/4)] = (90°, 104.4775°] has χ(G(X)) ≤ 5, i.e. splits into 5 parts of smaller diameter.
Proof. If G has no edge, 1 colour. Otherwise pick q with N(q) ≠ ∅. Either its neighbour directions lie in a closed hemisphere and Lemmas 5, 3, 4 give 5 colours (always the case for θ < arccos(−1/4) by Lemma 6), or (only at θ = arccos(−1/4)) Lemma 6 supplies a K₅ ⊃ K₄ and Corollary K′ (notes/p20_nonobtuse.md) gives 5 colours. ∎ (Superseded by Theorem B below.)

## Corollary H (hemisphere case)
If θ ∈ (90°, 120°) and X lies in a closed hemisphere {⟨x, e⟩ ≤ 0}, then χ(G(X)) ≤ 5.
Proof. Any q with N(q) ≠ ∅ has q ≠ ±e (q = −e would force ⟨y,e⟩ = −t > 0 for its neighbours). For y ∈ N(q): 0 ≥ ⟨y, e⟩ = t⟨q,e⟩ + sinθ⟨v_y, e_⊥⟩ with e_⊥ the (nonzero) projection of e to q^⊥, so ⟨v_y, e_⊥/|e_⊥|⟩ ≤ |t|⟨q,e⟩/(sinθ|e_⊥|) ≤ 0: closed hemisphere. Lemmas 5 (with the unit vector e_⊥/|e_⊥|), 3, 4. ∎

## Lemma 7 (far point)
Let V ⊂ S² (unit sphere of a 3-space) be finite with pairwise angles ≤ γ < 180°, a ∈ S², δ := max_{v∈V} ∠(a, v) ∈ (0°, 180°), attained at b ∈ V. For w ∈ V \ {b} let u_a, u_w be the unit tangent vectors at b toward a and w: u_a = (a − ⟨a,b⟩b)/sin δ, u_w = (w − ⟨w,b⟩b)/sin s with s = ∠(b,w) ∈ (0°, γ]. If δ ≤ 90°, or tan(γ/2) < |tan δ|/√2, then ⟨u_a, u_w⟩ > −1/√2 for every w ∈ V \ {b}.
Proof. a = cos δ·b + sin δ·u_a and w = cos s·b + sin s·u_w with u_a, u_w ⟂ b, so ⟨a,w⟩ = cos δ cos s + sin δ sin s ⟨u_a,u_w⟩, and ⟨a,w⟩ ≥ cos δ by the choice of b. If ⟨u_a,u_w⟩ ≤ −1/√2 this gives cos δ (cos s − 1) ≥ (1/√2) sin δ sin s > 0. For δ ≤ 90° the left side is ≤ 0: contradiction. For δ > 90° divide by 2 sin(s/2) > 0: |cos δ| sin(s/2) ≥ (1/√2) sin δ cos(s/2), i.e. tan(s/2) ≥ |tan δ|/√2 > tan(γ/2) ≥ tan(s/2): contradiction. ∎

## Lemma 8 (close point)
Let q, x ∈ X, φ = ∠(q, x) ∈ (0°, 180°), a = (x − ⟨x,q⟩q)/sin φ (a unit vector in q^⊥). Then ⟨v_y, a⟩ ≥ −|t| tan(φ/2)/sin θ for every y ∈ N(q).
Proof. y = tq + sinθ·v_y and x = cos φ·q + sin φ·a, so t ≤ ⟨y, x⟩ = t cos φ + sinθ sin φ ⟨v_y, a⟩, i.e. ⟨v_y, a⟩ ≥ t(1 − cos φ)/(sinθ sin φ) = t tan(φ/2)/sinθ. ∎

## Lemma 9 (azimuths are Π-directions)
For an edge q ~ p: Π = q^⊥ ∩ v_p^⊥ (since span(p,q) = span(q, v_p)), and for every y ∈ N(q): π_y = sinθ (v_y − ⟨v_y, v_p⟩ v_p). If moreover 0° < ∠(v_p, v_y) < 180°, this equals sinθ sin∠(v_p, v_y) · u_y with u_y the unit tangent vector at v_p toward v_y (as in Lemma 7 with b = v_p). ∎

## Theorem B (supersedes Theorem A)
Let t₁ = −0.344446091… be the unique root in (−1/2, 0) of 4t³ + 4t² − 2t − 1 (the cubic is strictly decreasing there: its derivative 12t² + 8t − 2 is negative at both ends of the interval and convex). If t₁ < t < 0, i.e. θ ∈ (90°, θ₁) with θ₁ = arccos t₁ ≈ 110.14798°, then every finite X ⊂ S³ with ⟨x, y⟩ ≥ t for all x, y ∈ X has χ(G_t(X)) ≤ 5, where G_t(X) joins the pairs with ⟨x,y⟩ = t. (Rational sufficient form: −0.344 ≤ t < 0.) In particular every finite spherical set in ℝ⁴ with diametral angle in (90°, arccos t₁) ≈ (90°, 110.14798°) splits into 5 parts of smaller diameter.
Proof. Let Q be the set of vertices of positive degree. If |Q| ≤ 5, give them distinct colours. Otherwise Q contains two distinct points q, x with ⟨q, x⟩ ≥ 0 (six nonzero vectors in ℝ⁴ cannot have pairwise negative inner products), so φ = ∠(q,x) ∈ (0°, 90°], tan(φ/2) ≤ 1. Put V = {v_y : y ∈ N(q)}; by Lemma 6 its pairwise angles are ≤ γ with cos γ = t/(1+t) > −1, and tan²(γ/2) = (1 − cos γ)/(1 + cos γ) = 1/(1 + 2t). With a from Lemma 8 and c := |t|/sinθ = |t|/√(1−t²) < 1: ⟨v, a⟩ ≥ −c for all v ∈ V, so δ := max_v ∠(a, v) ≤ ρ := arccos(−c) < 180°. Let p ∈ N(q) with v_p attaining δ.
- δ = 0: N(q) = {p} and Lemma 4(b′) holds trivially.
- 0 < δ ≤ 90°: Lemma 7 applies.
- 90° < δ ≤ ρ: |tan δ| ≥ |tan ρ| = √(1 − c²)/c, and tan(γ/2) < √(1−c²)/(√2 c) ⟺ c² (1 + 2 tan²(γ/2)) < 1 ⟺ c² < (1+2t)/(3+2t) ⟺ t²(3 + 2t) < (1 − t²)(1 + 2t) ⟺ 4t³ + 4t² − 2t − 1 < 0, true for t ∈ (t₁, 0). Lemma 7 applies.
By Lemma 7 and Lemma 9 the directions of π_w, w ∈ N(q) \ {p}, avoid the closed quarter {u ∈ Π : ⟨u, −u_a⟩ ≥ |u|/√2}, which contains a half-open quarter. Lemma 3 (θ < 120°) gives (a) and Lemma 4(b′) gives 5 colours. ∎
Numerical check: `code/thmB_check.py` (≈ 2·10⁴ (q, x) tests at θ = 95°–110.1°: 0 quarter violations, 0 improper colourings; at 112°–118° violations appear for pairs at angle ≈ 90°, as the bound predicts).

## What Theorem B leaves (θ ∈ [110.15°, 120°))
A counterexample X (minimal, so every vertex has degree ≥ 5) must have, for every q and every x ≠ q, ∠(q, x) > φ₀(θ) with tan(φ₀/2) = sinθ √((1+2t)/(3+2t))/|t| (φ₀ = 79.1° at 112°, 59.8° at 115°, 35.8° at 118°, → 0 at 120°): X is a spherical code with large minimal angle, and no vertex neighbourhood fits a cap of radius ρ*(θ) (|tan ρ*| = √2 tan(γ/2)).

## Theorem V (ssd reduction; all θ ∈ (90°, 180°))
Let t ∈ (−1, 0) and X ⊂ S³ finite with ⟨x, y⟩ ≥ t for all x, y ∈ X. If some u ∈ S³ has ⟨u, x⟩ > t for every x ∈ X — equivalently, conv X does not contain the ball B(0, |t|) (support function h_X(−u) < |t|), equivalently the closed caps of angular radius π − θ around the points of X do not cover S³ — then χ(G_t(X)) ≤ 5.
So a finite spherical set in ℝ⁴ with diametral angle θ > 90° that needs 6 parts is of **ssd type**: r_in(conv X) = |cos θ| (node D14's condition c − r_in = 0).
Proof. If X = ∅ there is nothing to prove. I := {u ∈ S³ : ⟨u,x⟩ > t ∀x ∈ X} is open and nonempty. Fix u* ∈ I \ X (possible: I is open, X finite) and x₁ ∈ X, so 0 < s₁ := ∠(u*, −x₁) < π; −x₁ ∉ Ω(X) := {u : ⟨u,x⟩ ≥ t ∀x} since ⟨−x₁, x₁⟩ = −1 < t. For a unit tangent vector w at u* let γ_w(s) = cos s·u* + sin s·w. For w near the direction w₁ of the geodesic from u* to −x₁ (which reaches −x₁ at s₁), γ_w(s₁) still violates the x₁-constraint, so s*(w) := min{s > 0 : γ_w(s) ∉ I} < s₁ < π exists and b(w) := γ_w(s*(w)) lies in Ω(X) \ I, i.e. its active set A(b) = {x : ⟨b,x⟩ = t} is nonempty. Distinct w give distinct b(w) (spherical polar coordinates around u* are unique for 0 < s < π). If |A(b(w))| ≥ 2 then b(w) lies in Z := ⋃_{x≠y} C_x ∩ C_y (C_x = {u : ⟨u,x⟩ = t}), a finite union of circles and points; the direction map u ↦ (tangent direction at u* of the geodesic to u) is smooth on S³ \ {±u*}, so the directions of the points of Z \ {±u*} form a set of measure zero on the 2-sphere of tangent directions (exit points are never ±u*). Hence for w in a set of positive measure, A(b(w)) = {x₀} is a single point; excluding the finitely many b lying on a great circle through x₀ and another point of X \ {x₀} (each such great circle meets C_{x₀} in two points; −x₀ ∉ X), we get b ∈ Ω(X) with: ⟨b, x₀⟩ = t, ⟨b, x⟩ > t for x ≠ x₀, and span(b, x₀) ∩ X ⊆ {x₀, b}.
Put X' = X ∪ {b}. All inner products in X' are ≥ t, G_t(X') ⊇ G_t(X) as induced subgraph, and N_{X'}(b) = {x₀}. Lemma 4 for X' with q := b, p := x₀: (a) holds because X' ∩ span(b, x₀) ⊆ {b, x₀}; (b) holds trivially (N(b) \ {x₀} = ∅). So χ(G_t(X)) ≤ χ(G_t(X')) ≤ 5. ∎
Remarks. (1) Corollary H is the special case "X in a closed hemisphere" (then 0 ∉ int conv X), now for all θ ∈ (90°, 180°). (2) Numerical check `code/vcheck.py`: 280 generated sets at θ = 95°–140°, virtual neighbour found and the colouring proper in all. (3) In an ssd-type set every vertex x has N(x) spanning the tangent facet F_x = conv N(x) of conv X, with tx in its relative interior (any supporting hyperplane of conv X ⊇ B(0,|t|) through tx is the ball's tangent hyperplane {⟨·,x⟩ = t}, so tx lies in the relative interior of a 3-dimensional facet); hence deg x ≥ 4 and 0 lies in the interior (in x^⊥) of conv{v_y : y ∈ N(x)}, v_y = (y − tx)/√(1−t²); ssd-type sets have no isolated vertices (an isolated x gives h_X(−x) < |t|). (Any inscribed ball B(c, ρ) ⊂ conv X has ρ ≤ |t| as well: ρ ≤ |t| + ⟨c,x⟩ for every x with a neighbour, average over a convex representation of 0.)
Review: fresh reviewer 2026-12-01 23:36 UTC with statement and full proof inline: CORRECT WITH MINOR FIXES (choice u* ∉ X, exclusion of ±u* in the measure-zero step, notation in remark (3)); fixes applied; numerical test by the reviewer: 100 configurations incl. 96 with θ ≥ 120°, all proper.

## Lemma D5 (degree at most five)
Let θ < 120° (t > −1/2). If some q ∈ X has 1 ≤ deg q ≤ 5, then χ(G_t(X)) ≤ 5.
Proof. V := {v_y : y ∈ N(q)} has |V| ≤ 5 points with pairwise angles ≤ γ < 180° (Lemma 6), so no two are antipodal and the azimuth (direction of the projection to v^⊥) of every w ∈ V \ {v} around v ∈ V is defined. Call v good if these azimuths miss some half-open quarter. If |V| ≤ 4 every v is good (at most 3 azimuths leave a gap ≥ 120°). Let |V| = 5 and suppose no v is good. Then around each v the other four azimuths are distinct with all four gaps equal to 90° (a gap > 90° would contain a half-open quarter): a perfect cross. At v₁ let a, b be the points in opposite directions, c, d those in the perpendicular opposite directions; then a, v₁, b lie on one great circle Γ and c, v₁, d on the great circle Γ'' ⟂ Γ at v₁. From a, the points v₁ and b lie along Γ: if in the same direction, a has at most three distinct azimuths and is good; if in opposite directions, a's cross puts c, d in opposite directions on a great circle Γ' ⟂ Γ at a. Γ' ≠ Γ'' (otherwise Γ'' meets Γ at v₁ and a, so a = −v₁), hence {c, d} ⊆ Γ' ∩ Γ'' = {z, −z}, so c = −d: antipodal, impossible. So some v_p ∈ V is good; by Lemma 9 the Π-directions of N(q) \ {p} miss a half-open quarter, and Lemma 3 with Lemma 4(b′) give 5 colours. ∎

## Theorem B″ (extends Theorem B to arccos(−1/√6) ≈ 114.0948°)
Every finite X ⊂ S³ with ⟨x,y⟩ ≥ t for all x, y ∈ X and −1/√6 < t < 0 has χ(G_t(X)) ≤ 5. In particular every finite spherical set in ℝ⁴ with diametral angle θ ∈ (90°, arccos(−1/√6)) ≈ (90°, 114.0948°) splits into 5 parts of smaller diameter.
Notation. For t ∈ (−1/2, 0) let φ₀ = φ₀(t) ∈ (0°, 180°) be given by tan(φ₀/2) = sinθ·√((1+2t)/(3+2t))/|t| (sinθ = √(1−t²)).
Step 1 (close pairs; Theorem B's argument). Let q ∈ X have a neighbour and x ∈ X \ {q} with ∠(q,x) = φ < φ₀ (φ ≤ 90°). Then χ(G_t(X)) ≤ 5. Indeed c := |t| tan(φ/2)/sinθ < |t| tan(φ₀/2)/sinθ = √((1+2t)/(3+2t)) < 1, and the proof of Theorem B (Lemma 8: all v_y within δ ≤ ρ = arccos(−c) of a; Lemma 7: the case δ ≤ 90° or c² < (1+2t)/(3+2t); Lemmas 9, 3, 4) goes through verbatim with c in place of |t|/sinθ.
Step 2 (constants). On (−1/2, 0) the equation cos φ₀ = |t| is equivalent to tan²(φ₀/2) = (1+t)/(1−t), i.e. (1−t²)(1+2t)/((3+2t)t²) = (1+t)/(1−t), i.e. (3+2t)t² = (1−t)²(1+2t), i.e. 6t² = 1. So cos φ₀ − |t| has constant sign on (−1/√6, t₁]; at t = cos 113° it is 0.2931 − 0.3907 < 0. Hence cos φ₀(t) < |t| < 1/√6 for −1/√6 < t ≤ t₁ (and φ₀ ≥ 90° for t ≥ t₁).
Step 3 (proof). For t > t₁ use Theorem B. Let −1/√6 < t ≤ t₁ (so 109.47° < θ < 114.095°) and suppose χ(G_t(X)) ≥ 6. Choose Y ⊆ X with G_t(Y) = G_t(X)[Y] 6-vertex-critical; Y satisfies the hypotheses. Every vertex of G_t(Y) has degree ≥ 5 (criticality), hence ≥ 6 by Lemma D5 (θ < 120°). By Step 1 every pair of distinct points of Y has angle ≥ φ₀, i.e. inner product ≤ cos φ₀ < 1/√6; all inner products are ≥ t > −1/√6. So |⟨y,y'⟩| < 1/√6 for all y ≠ y' in Y. G_t(Y) is K₄-free (four points pairwise at inner product t need 1 + 3t ≥ 0, false for t < −1/3) with minimum degree ≥ 6, so by Turán's theorem |Y|²/3 ≥ e ≥ 3|Y|, |Y| ≥ 9, and |Y| = 9 would force e = 27 and G_t(Y) = T(9,3) = K_{3,3,3}, which is 3-colourable; so N := |Y| ≥ 10. Welch's bound: Σ_{y,y'} ⟨y,y'⟩² = ‖Σ_y y yᵀ‖_F² ≥ (tr Σ y yᵀ)²/4 = N²/4, so some y ≠ y' has ⟨y,y'⟩² ≥ (N−4)/(4(N−1)) ≥ 6/36 = 1/6. Contradiction. ∎
Remark. The two constraints |t| < W(10) and cos φ₀ < W(10) (W(N)² = (N−4)/(4(N−1))) meet exactly at t² = 1/6. With |Y| ≥ 11 (Gallai: a 6-critical graph on ≤ 10 vertices is a join; in a K₄-free spherical diameter graph a join A ∨ B has B independent and A on a circle or on a 2-sphere, hence χ(A) ≤ 4) the bound becomes θ < 114.19° (cos φ₀ = W(11)); Welch alone cannot pass cos φ₀ = 1/2 (t = −0.4221042, θ = 114.9675°). Constants: code/thmBp_const.py.
Exact forms (reviewer): with D := 1 + 2t + 2t² > 0, cos φ₀ = (4t³ + 4t² − 2t − 1)/D and cos φ₀ − |t| = (1 + t)(6t² − 1)/D; so φ₀ ≤ 90° iff t ≤ t₁, and cos φ₀ < |t| iff t² < 1/6 (on (−1/2, 0)).
Review: fresh reviewer 2026-12-02 (statement and full proof inline): CORRECT WITH MINOR FIXES (constant in this remark; notation v_y) — applied; endpoint 114.094842552°.

## Lemma 3* (special points are harmless for θ > 120°)
Let 120° < θ < 180°, q ~ p, and let p′, q′ be the points of the great circle C = S³ ∩ W with ⟨p′, q⟩ = t, ⟨q′, p⟩ = t, p′ ≠ p, q′ ≠ q (the reflections of p in q and of q in p). Then X ∩ W \ (B5 ∪ {p, q}) lies on the closed arc A of C from p′ to q′ through −m (length 3θ − 360° < θ), and every special point z ∈ X ∩ A has N(z) ⊆ B5 ∪ {p, q}, with q ∈ N(z) only for z = p′ and p ∈ N(z) only for z = q′.
Proof. For θ > 120° the triangle conv(p, q, c₀) of Lemma 2 has |c₀| > 1, so R := {w ∈ W : |w| ≤ 1, w in the triangle} has extreme points p, q and the arc A; X ∩ W \ B5 consists of unit vectors of R. For z ∈ A the linear form ⟨·, z⟩ on R has minimum at an extreme point; ⟨p, z⟩ ≥ t and ⟨q, z⟩ ≥ t with equality only for z = q′ resp. z = p′, and ⟨z′, z⟩ ≥ cos(3θ − 360°) > cos θ for z′ ∈ A. For y ∈ N(z), ⟨y_W, z⟩ = ⟨y, z⟩ = t. If y ∉ B5, then y_W ∈ R (the inequalities ⟨y,p⟩ ≥ t, ⟨y,q⟩ ≥ t, ⟨y,m⟩ ≤ h₀ and |y_W| ≤ 1), so t is the minimum of ⟨·, z⟩ on R and is attained at y_W: impossible for interior arc points (minimum > t), and for z = p′ (resp. q′) it forces y_W = q (resp. p), the unique minimiser, hence y = q (resp. y = p) since y is a unit vector. Otherwise y ∈ B5. (⟨p, p′⟩ − t = 2t² − 1 − t = (2t+1)(t−1) > 0 makes q the unique minimiser at p′.) ∎

## Lemma 4* (θ > 120°)
Let 120° < θ < 180°, q ~ p, and suppose some half-open quarter Q of Π contains the direction of no π_y with y ∈ N(q) \ {p}, π_y ≠ 0. Then χ(G_t(X)) ≤ 5.
Proof. Colour 5: B5 ∪ {p}; q: the colour of Q (its ordinary neighbours avoid Q by hypothesis; its special neighbour p′, if any, gets another colour); every special point of the open arc A° (all its neighbours lie in B5, Lemma 3*): the colour of Q; q′ (if in X): any quarter colour; p′ (if in X): a quarter colour different from that of Q; every other x by the quarter of π_x. Special points are pairwise at angle < θ (they lie on A) and adjacent only to B5 ∪ {p, q}; the remaining checks are those of Lemma 4. ∎
Consequences for θ ∈ (120°, 180°): Lemma 5 (top neighbour) and Lemma D5 hold with Lemma 4* in place of Lemmas 3, 4 — in Lemma D5, if V contains an antipodal pair, either endpoint has at most three defined azimuths and is good; otherwise the original perfect-cross argument applies unchanged (π_y = sinθ(v_y − ⟨v_y, v_p⟩v_p) for every y ∈ N(q)).
Review: fresh reviewer 2026-12-02 00:06 UTC (statements and proofs inline): CORRECT WITH MINOR FIXES (last step of Lemma 3*, parenthesis in Lemma 4*, simplified D5 case) — applied; reviewer's numerical test: 140 configurations, 2,738 edges, θ from 120.001° to 179.999°, no monochromatic edge. So for θ ∈ (90°, 180°) \ {120°} a 6-critical counterexample has minimum degree ≥ 6. (At θ = 120° the special point −m forms an equilateral triangle with p, q and its other neighbours project onto the chord [p, q]: Lemma 3* fails exactly at the type-3 crux.)

## Lemma Tri120 (θ = 120°, a great-circle triangle)
Let t = −1/2 and p, q, r ∈ X with p + q + r = 0 (a triangle of G; at 120° every triangle is of this form). Put W = span(p, q) ∋ r, Π = W^⊥, D_v = directions of π_y for y ∈ N(v) \ {p, q, r} (v ∈ {p, q, r}). If one of D_p, D_q, D_r misses some half-open quarter of Π, then χ(G_t(X)) ≤ 5.
Proof. (a) {w ∈ W : ⟨w,p⟩, ⟨w,q⟩, ⟨w,r⟩ ≥ −1/2} is the triangle T = conv(p, q, r), so x_W ∈ T for all x ∈ X, and X ∩ W = {p, q, r} (the only unit vectors of T). (b) The bilinear form on T × T has minimum −1/2 at vertex pairs, so adjacent x, y ∉ W have ⟨π_x, π_y⟩ ≤ 0. (c) For y ∈ N(p) \ {q, r}, y_W lies on the side [q, r] of T; hence N(p) ∩ N(q) = {r}, N(q) ∩ N(r) = {p}, N(p) ∩ N(r) = {q}. Colouring (say D_p misses the quarter Q_1 after rotation): p ↦ 1, q ↦ 3, colour 5 := {r} ∪ M with M = {y ∈ N(q) \ {p, r} : π_y ∈ Q_3}, all other x by the quarter of π_x. M is independent (one quarter, by (b)) and M ∩ N(r) = ∅ by (c). p's neighbours are q (colour 3), r (colour 5) and points with directions outside Q_1; q's neighbours are p (1), r (5), M (5) and points with directions outside Q_3; r's neighbours carry colours 1, 3 or quarter colours; the quarter classes are independent by (b). ∎

## Corollary (minimum degree six for all θ ∈ (90°, 180°))
A 6-vertex-critical G_t(X) has minimum degree ≥ 6 for every θ ∈ (90°, 180°): Lemma D5 (θ < 120°), Lemma D5 with Lemma 4* (θ > 120°), and at θ = 120°: a vertex in a triangle with degree ≤ 5 has |D_v| ≤ 3, which misses a quarter (Lemma Tri120); a vertex q in no triangle has no special points on its edges (−(p+q) ∈ X would be a triangle) and no antipodal neighbour directions, so the proof of Lemma D5 applies.

## Corollary (structure of a counterexample in [arccos t₁, 120°))
A finite spherical set with diametral angle θ ∈ [110.148°, 120°) needing 6 parts is of ssd type (Theorem V), has minimum degree ≥ 6 (Lemma D5), and around every vertex q every neighbour direction v_p sees the other neighbour directions in all four half-open quarters ("all-bad", Lemma 4(b′)); moreover no point of X lies within φ₀(θ) of a vertex (Theorem B's proof; φ₀ = 79.1° at 112°, 59.8° at 115°, 35.8° at 118°). Numerically, all-bad neighbour configurations need ≥ 6 directions and diameter ≳ 130° for 8 directions (code/q1_anneal.py), i.e. only θ ≳ 113° admits them locally.

## Connection with Katz (1989) and Katz–Mémoli–Wang (arXiv:2301.13076, v3 withdrawn)
- Katz's notions: y ∈ Y is *held* if the unit tangent vectors at y toward its comaximal points form a taut set (0 in their convex hull), i.e. 0 ∈ conv V_y in our notation; Y is *pointwise extremal* if every point is held. Remark (3) of Theorem V: ssd-type sets are pointwise extremal. Katz: pointwise extremal sets of diameter < 2π/3 span anti-self-polar (= Lovász strongly self-dual) polytopes.
- KMW (v2, Section 4) only *suggest* extremal sets as candidate counterexamples in ℝ⁴ (65 numerical configurations on S³, all with χ = 5); they prove e(G(P)) ≥ 3f₀ − 5 for anti-self-polar 4-polytopes (Theorem 4.21, from Kalai's g₂ ≥ 0) and conjecture equality (Conjecture 4.22) and e(G(X)) ≤ 3|X| − 5 for every X ⊂ S³ of diameter > π/2 (Conjecture 4.23). No statement like Theorem V or Theorem B appears there (text checked: /tmp extraction of the v2 PDF, 23 pages).
- Conditional corollary: KMW Conjecture 4.23 (e(G(X)) ≤ 3|X| − 5 for every finite X ⊂ S³ of diameter > π/2) implies Borsuk's conjecture for all finite spherical sets in ℝ⁴: a 6-critical induced Y ⊆ X has diameter θ and minimum degree ≥ 6 (Corollary "minimum degree six"), so e(G(Y)) ≥ 3|Y| > 3|Y| − 5. (KMW themselves derive only χ ≤ 6 from it by degeneracy.) This covers 90° < θ < 180°; θ < 90° (Kupavskii) and θ = 90° (Lemma N′) are settled (`notes/p19_orthogonality.md`), and θ = 180° gives a matching. More weakly, it suffices that every ssd-type set has a vertex of degree ≤ 5 (Theorem V).
Review (Lemma Tri120, Corollary "minimum degree six", this conditional corollary): fresh reviewer 2026-12-02 00:20 UTC, statements and proofs inline: CORRECT WITH MINOR FIXES (scope of the conditional corollary) — applied.

## Pocket test (numerical, code/pocket.py)
For ssd-type X and a vertex x, X⁻ = X \ {x} is usually not of ssd type; a virtual point b with one active constraint y₀ ∈ X⁻ gives the edge-plane 5-colourings of X⁻ ∪ {b} (rotation free), and x can be added when N(x) misses a colour. One such vertex suffices for χ(G(X)) ≤ 5, for every θ (no special points: b is generic). On 80 ssd sets of D14 (θ = 104.5°–117.2°) every set has ≥ 5 such vertices (57 sets: all vertices). For deg x = 5 the method fails only if, for every admissible b, exactly one neighbour of x falls in colour 5 and the other four project to a perfect cross in Π(b, y₀).

## Status of D13 after Theorems B and V
- θ ∈ (90°, arccos t₁) ≈ (90°, 110.148°): every finite spherical set splits into 5 parts (Theorem B).
- θ ∈ [arccos t₁, arccos(−2/3)) ≈ [110.148°, 131.81°): only ssd-type sets (caps of radius π − θ around X cover S³) can fail (Theorem V); D13 = D14 restricted to this window.
- θ ≥ 131.81°: Proposition S.

## Consequences for D13
- Open window shrinks from (90°, 131.81°) to [arccos t₁, 131.81°) ≈ [110.148°, 131.81°) (Theorem B).
- In [110.148°, 120°) a counterexample has 0 ∈ int conv X (Corollary H), every vertex q of positive degree has neighbour directions v_y not in any closed hemisphere (Lemma 5), and for every directed edge (q, p) some neighbour direction lies in every half-open quarter of Π_{pq} (Lemma 4(b′) fails for every choice).
- Lemmas 1, 2, 4 hold for all θ ∈ (90°, 180°); for θ ≥ 120° the extra special points X ∩ W \ (B5 ∪ {p,q}) lie on the arc of the great circle pq opposite to m.

## Lean
Statement shape (Mathlib): ∀ X : Finset (EuclideanSpace ℝ (Fin 4)), (∀ x ∈ X, ‖x‖ = 1) → (∀ x ∈ X, ∀ y ∈ X, t ≤ inner x y) → −0.344 ≤ t → t < 0 → ∃ c : X → Fin 5, ∀ x y, inner x y = t → c x ≠ c y. Ingredients: finite-dimensional inner product geometry only (projections onto a 2-plane, half-open angular sectors, a bilinear minimum over a triangle, Carathéodory in ℝ³).
