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

## Consequences for D13
- Open window shrinks from (90°, 131.81°) to [arccos t₁, 131.81°) ≈ [110.148°, 131.81°) (Theorem B).
- In [110.148°, 120°) a counterexample has 0 ∈ int conv X (Corollary H), every vertex q of positive degree has neighbour directions v_y not in any closed hemisphere (Lemma 5), and for every directed edge (q, p) some neighbour direction lies in every half-open quarter of Π_{pq} (Lemma 4(b′) fails for every choice).
- Lemmas 1, 2, 4 hold for all θ ∈ (90°, 180°); for θ ≥ 120° the extra special points X ∩ W \ (B5 ∪ {p,q}) lie on the arc of the great circle pq opposite to m.

## Lean
Statement shape (Mathlib): ∀ X : Finset (EuclideanSpace ℝ (Fin 4)), (∀ x ∈ X, ‖x‖ = 1) → (∀ x ∈ X, ∀ y ∈ X, t ≤ inner x y) → −0.344 ≤ t → t < 0 → ∃ c : X → Fin 5, ∀ x y, inner x y = t → c x ≠ c y. Ingredients: finite-dimensional inner product geometry only (projections onto a 2-plane, half-open angular sectors, a bilinear minimum over a triangle, Carathéodory in ℝ³).
