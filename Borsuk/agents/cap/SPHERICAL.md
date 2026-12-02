# SPHERICAL.md — the crux r = 1/3 on the circumsphere: exact structure, tube capacity, plane-stars (agent cap)

Labels: PROVED (proof below; fresh reviewer verdicts 2026-12-02 ≈22:40 UTC: A1, T1, T2, R, K33, P1 PASS; A2, M, L PASS WITH FIXES
(applied); B-VOL FAIL as a universal barrier → downgraded to a remark) / NUMERICAL (script, Monte Carlo; Q(φ) cross-checked by brute force, qcheck.py) / OPEN.
Notation: fan cells T = closed spherical regular tetrahedra
(circumradius 75.52°, diameter 131.81°, inward facet normals ν_1..ν_4 pairwise at 60°, 37.76° from the centre); Q Haar.
Spherical case: X = R·Y, R² = 1/3, Y ⊂ S³ closed; diam X ≤ 1 ⟺ angular diameter of Y ≤ 120°; diametral pairs = pairs at exactly 120°.
E(Y) := E_Q[#cells containing a diametral pair] (= E_1(R·Y)).  The extremal known set is the star Y₀ = {p} ∪ Σ, Σ = S(−p, 60°).

## 1. Arc form and great circles (PROVED)
**A1.** A cell T (geodesically convex, diameter < 180°) contains s, t with ∠(s,t) = 120° iff it contains the 120°-arc [s,t].
So E(Y) = E[#cells containing a diametral arc of Y]; equivalently T is bad iff diam(Y ∩ T) = 120°.
**A2 (great-circle lemma).** For every great circle C, Y ∩ C is either contained in a closed arc of length ≤ 120° (≤ 1 unordered diametral
pair: its ends) or is an equilateral triple (3 diametral pairs).  *Proof.* If Y ∩ C lies in a closed half-circle, its shorter-arc diameter is its
span, ≤ 120°.  Otherwise 3 of its points are in no half-circle; their 3 gaps sum to 360° and each gap is their mutual distance ≤ 120°, so
all gaps are 120°; a fourth point inside a gap would be > 120° from the opposite vertex. ∎
**A3.** Capture of the arc A ⊂ C by T ⟺ the arc T ∩ C (length α_T(C) ≤ 131.81°) covers A ⟺ α_T(C) ≥ 120° and the midpoint n of A is within
(α_T(C) − 120°)/2 ≤ 5.9° of the midpoint of T ∩ C.

## 2. Medial surface (PROVED)
Y and −Y are ≥ 60° apart (∠(s,−t) = 180° − ∠(s,t)).  Diametral pairs (s,t) ↔ closest pairs (s, c = −t) at exactly 60°.
H := {z : d(z,Y) = d(z,−Y) = 30°} = geodesic midpoints of closest pairs.  Each z ∈ H has a UNIQUE pair (s,c): s, c ∈ ∂B(z,30°) with
∠(s,c) = 60° forces c antipodal to s on that 2-sphere.  Unit normal n(z) (tangent at z towards s); then
  s = (√3/2) z + n/2,   t = −(√3/2) z + n/2,   n = s + t (midpoint direction of the arc),   z = (s − t)/√3 (chord direction).
H = −H, n(−z) = n(z); z ∈ H avoids the open balls B°(s(z'),30°), B°(c(z'),30°) for all z' ∈ H (else d(z,Y) < 30° or d(z,−Y) < 30°):
a two-sided 30°-ball condition.  Whitney data (reviewer): with a = cos 30°, b = sin 30°, adding ⟨s,c'⟩ ≤ ½ and ⟨s',c⟩ ≤ ½ gives
b|n − n'| ≤ a|z − z'| (|n − n'| ≤ √3|z − z'|), and ball avoidance gives |⟨n, z' − z⟩| ≤ (a/2b)|z' − z|²; these are the C^{1,1} Whitney
conditions (value 0, gradient n on H), so H lies in a C^{1,1} surface with normal n, and at area-density points of H the shape operator
S (dn = −S dz) has |κ_i| ≤ √3.  ds = ½(√3 − S)dz, dt = −½(√3 + S)dz.  Star: S = √3·I on S(p,30°) (s ≡ p), S = 0 on p^⊥ (n ≡ −p).

## 3. Tube capacity (PROVED; tight for the star)
**T1.** The open geodesic segments from z ∈ H towards s(z) and towards c(z), length 30° each, are pairwise disjoint.
*Proof.* Let w be on [z, s(z)] at distance τ ∈ (0,30°) from z.  B(w, 30°−τ) ⊂ B(z,30°) touches ∂B(z,30°) only at s(z), and
Y ∩ B°(z,30°) = ∅, so s(z) is the unique closest point of Y to w and d(w,Y) = 30° − τ; also d(w,−Y) ≥ 60° − d(w,Y) = 30° + τ and
∠(w, c(z)) = 30° + τ.  So τ = (d(w,−Y) − d(w,Y))/2 and z = the point at distance 30° from s(z) = the closest point, beyond w: both are
determined by w.  The c-side is symmetric, and the two sides are separated (d(·,Y) < d(·,−Y) on the s-side). ∎
**T2.** Hence (area formula for the Lipschitz map Φ(z,τ) = cos τ·z + sin τ·n(z), Jacobian J = (cos τ − κ₁ sin τ)(cos τ − κ₂ sin τ),
≥ 0 at a.e. point of H since |κ_i| ≤ √3; in any case ∫J ≤ ∫|J| = vol(image)):
  ∫_H (a₀ + a₂ κ₁κ₂) dA = vol(tube) ≤ 2π²,   a₀ = π/6 + √3/4 = 0.95661,  a₂ = π/6 − √3/4 = 0.09059.
With the Gauss equation K = 1 + κ₁κ₂ (a₀ − a₂ = √3/2): for closed H,  (√3/2)·area(H) + 2π a₂ χ(H) ≤ 2π².
Pointwise κ₁κ₂ ≥ −3 gives area(H) ≤ 2π²/(a₀ − 3a₂) = 28.8.
**Star.** H = S(p,30°) ∪ S(−p,30°) ∪ p^⊥ (χ = 6, area 6π): (√3/2)·6π + 12π a₂ = 19.739 = 2π².  The star's tube tiles S³:
B(±p, 60°) (star chords) and the shell 60°–120° (Σ chords).  E-to-tube ratios: star chords 0.2025/7.718 = 0.0262, Σ chords
0.2025/12.021 = 0.0168.  A bound E ≤ λ·tube with λ < 1/(2π²) = 0.0507 would give UB(1) — but see §6 (it is false for small pieces).

## 4. Local realizability (PROVED, second order)
For z ∈ H and h, h' ∈ T_zH:  cos∠(s(z+h), c(z+h')) = ½ − ⅛ (h − h')ᵀ(3 − S²)(h − h') + O(|h|³ + |h'|³).
(Uses ⟨s, d²c[h,h]⟩ = −¾|h|² + ¼|Sh|², ⟨ds h, dc h'⟩ = ¼ hᵀ(3 − S²)h'.)  So compatibility near z (∠(s,c) ≥ 60°) forces |κ_i| ≤ √3
and every |κ_i| < √3 is realizable on small patches.  At |κ| → √3 a patch of size δ needs third-order help: generic near-extreme patches
have size O(√3 − |κ|) (the exact star and Σ are the exceptional full spheres).  Complete bipartite 120°-structures K_{3,3} are
impossible on S³ (the s- and t-difference spaces would have to be orthogonal to the other side's span), so exact saddles κ = (√3, −√3)
occur on no open piece of H.

## 5. Plane-stars (focal structure of umbilic families)
Every umbilic piece of H (S = κI, κ = cot ρ) has all its arcs on great circles through the focal point q at distance ρ from H; q lies
on each arc at offset φ = 90° − ρ from the arc midpoint.  **Plane-star (q, φ, W)**, W ⊂ S² (unit directions ⊥ q):
  s_w = cos(60°−φ) q + sin(60°−φ) w,   t_w = cos(60°+φ) q − sin(60°+φ) w,   w ∈ W.
φ = 60°: star at q (s ≡ q); φ = 0: Σ-sphere S(q,60°).
**P1 (admissibility, PROVED).** ⟨s_w,t_{w'}⟩ = cos a cos b − sin a sin b⟨w,w'⟩ ≥ cos(a+b) = −½ (a = 60°−φ, b = 60°+φ, equality iff w = w');
⟨s_w,s_{w'}⟩ ≥ −½ always (a ≤ 60°); ⟨t_w,t_{w'}⟩ ≥ −½ ⟺ ⟨w,w'⟩ ≥ c(φ) = −(½ + cos²b)/sin²b.  So the family is admissible iff
diam(W) ≤ D(φ) = arccos c(φ): 180° at φ = 0, 60° (full spheres: Σ, star), 134.3° (φ = 10°, 50°), 123.1° (20°, 40°), 120° (30°).
**P2 (capture, NUMERICAL, qphi.py, qw.py — exact per-sample test, 30–40k cell samples, s.e. ≤ 0.003).**  Capture ⟺ the cell of q contains
an arc through q in a direction of W:  −A_j cot(60°−φ) ≤ ⟨w,ν_j⟩ ≤ A_j cot(60°+φ) (A_j = ⟨q,ν_j⟩).
| φ | 0 | 10° | 20° | 30° | 40° | 50° | 60° |
|---|---|---|---|---|---|---|---|
| full W = S² (not admissible for 0<φ<60°) | 0.200 | 0.311 | 0.350 | 0.388 | 0.354 | 0.290 | 0.200 |
| W = admissible cap of diameter D(φ) | 0.200 | 0.169 | 0.158 | 0.146 | 0.135 | 0.126 | 0.2025 |
P(the cell of q has SOME 120°-arc through q) = 0.993 (misc1.py).  So focal points are not scarce: the capacity is entirely in the
diameter constraint on direction sets.  The admissible partial plane-star at φ = 30° has E/tube = 0.146/4.65 = 0.0314 > star's 0.0262.

## 6. What a capacity proof must do (barriers; PROVED where stated)
**Remark (volume charging; reviewer: not a universal barrier).** The specific estimate "each bad cell T carries W_T ⊂ R(T) ∩ N(Y),
vol W_T ≥ v, R(T) a congruent copy of R₀ attached to the cell" yields only E ≤ 5·vol N(Y)/(2π²)·(vol R₀/v) ≥ 5 vol N(Y)/(2π²), which is
≥ 2.5 for N = N₃₀(Y) at the star (vol π²).  So charging to volumes of Y's neighbourhood cannot certify E < 1; sharper uses of the
witnesses are not excluded.  The natural capacity lives on the 2-dim object H (tube capacity), not on volumes of Y.
**B-SMALL (PROVED).** No inequality E ≤ λ·tube(H) holds: one diametral pair has E = p(120°) ≈ 0.0033 > 0 and tube 0; partial
plane-stars have E/tube → ∞ as diam(W) → 0.  Any valid inequality must combine the tube capacity (big pieces) with a clustering
bound for nearby chords (small pieces) — the overlap problem.
**B-FOCAL (NUMERICAL).** Counting "stars/Σ-spheres" (focal points) is not a capacity: one focal point with all offsets and
directions captures with probability 0.993; the full φ = 30° plane-star alone 0.388.  Only the direction-set diameter bound D(φ)
(and its cross-family analogues) brings single structures down to ≤ 0.2025.
**OPEN (the missing lemma, spherical case).** A union bound for C^{1,1} medial surfaces: P(QC ∩ H̃ ≠ ∅) ≤ F(H) with F additive over
clusters and F ≤ λ·tube on big pieces, λ·2π² < 1.  Kac–Rice/envelope bounds need dS (unbounded for C^{1,1}); first-order "sausage"
bounds (sweeping) exist but lose constant factors; exact union values are known only for the plane-star families above.

## 7. Off the sphere (NUMERICAL + OPEN)
Cap model: x ↦ cap B(x̂, ρ(|x|)), ρ(a) = 90° − θ(a,a)/2, θ(a,b) = arccos((a²+b²−1)/(2ab)).  θ(a,b) ≤ (θ(a,a)+θ(b,b))/2 on
[ρ₀, R]² (grid check, misc1.py; ρ₀ = 0.5178) ⇒ the caps {C_x} and {−C_y} have disjoint interiors (a packing).  Diametral pairs with
|x| ≠ |y| leave a gap up to 3.1°, so T1's exact tube fails off the sphere; 3-dim chord families appear.  No capacity statement yet.

## 8. Plane family is Lagrangian (PROVED; consistent with Hoffman–Osserman, surfaces in S³ have flat normal bundle)
G(2,4) ≅ S² × S² (self-dual / anti-self-dual parts of the unit bivector z ∧ n); SO(4) = SO(3) × SO(3) acts factorwise.  For the arc
planes P(z) = span(z, n(z)), z ∈ H: moving z by h ∈ T_zH gives the plane displacement L = [h | −Sh] ∈ Hom(P, P^⊥); its conformal and
anti-conformal parts are ½M₊h, ½M₋h with M± = [[1, ∓κ₂],[±κ₁, 1]] (principal frame), det M₊ = det M₋ = 1 + κ₁κ₂ = K.
So where K ≠ 0 the plane family (oriented Grassmannian, P oriented by (z,n)) is locally the graph of an area-preserving map between
open subsets of S² (a Lagrangian surface for ω₁ − ω₂); umbilic pieces
(plane-stars) give graphs of isometries, Σ/star included.  The Hopf chord field (agent ub's barrier) has planes {a} × S² (complex lines),
which is not Lagrangian: the four-distance compatibility (Lemma G) is what excludes such "fat" plane families.
Capture in these terms: T ⊇ arc ⟺ its plane is in the long-plane set N_T = {P : α_T(P) ≥ 120°} (a neighbourhood of 3 EE + 4 VF planes)
and the arc position matches within (α_T(P) − 120°)/2 (§1 A3).

## 9. Maximal sets (OPEN, structural)
WLOG Y maximal (E is monotone in Y): Y = {x : d(x,−Y) ≥ 60°}, every boundary point of Y has a partner.  If H were always a closed
surface for maximal Y (true for the spherical Reuleaux triangle on S², where H is a closed C^{1,1} curve of six 30°-circle arcs with
curvature ±√3), small pieces could not occur and B-SMALL would disappear: UB(1) on the sphere would reduce to a per-component kinematic
bound P_cap(C) ≤ λ·tube(C), λ < 1/(2π²), for closed realizable components C (star: λ = 0.0262).  Probably false in general (heuristic,
unverified): if −Y contains c₁, c₂ at 60° and Y contains y₀ on their bisector at 54.7°–60° from the midpoint m (so ∠(y₀,cᵢ) ≥ 60°),
then the arc c₁c₂ cannot be added to −Y (it is < 60° from y₀), and m is a gap point with d(m,−Y) = 30°, d(m,Y) ≈ 55°: the bisector
of Y and −Y near m has depth > 30°, so H has boundary there.  Then a per-component bound needs a boundary-length term, which the
tube capacity does not control (B-SMALL persists in the form "B-BOUNDARY").


## 10. Conclusion of this node (agent cap, 2026-12-02 ≈22:50 UTC)
- **No proof of UB(1) at r = 1/3.**  What exists: an exact spherical structure theory (§1–§4, §8, reviewed), a tight global capacity
  (tube capacity, equality for the star), and the reason it does not close the argument: E is a UNION probability over a 2-dim family, and
  every known way to bound a union (Kac–Rice/envelope: needs dS, unbounded for C^{1,1}; Markov/Fubini: grazing captures; patch covering:
  the fat base (shared midpoint/endpoint/focal point) is counted once per patch — ≈ 2× on the star even with per-axis tiles (§11); volume charging:
  §6 remark) loses either regularity or a constant factor larger than the room 2.47.
- **Reduction (spherical stratum).** UB(1) for X ⊂ S(0, 1/√3) ⟸ a first-order kinematic union bound
  P_cap(H) ≤ λ·Tube(H) + (boundary/cluster term) with λ < 1/(2π²) = 0.0507 and the extra term controlled for admissible H.
  Constants: star λ = 0.0262, Σ 0.0168, admissible φ = 30° partial plane-star 0.0314.  The extra term is necessary (B-SMALL; B-BOUNDARY
  heuristic for maximal sets).  Off the sphere (§7) no capacity is known: the cap model is a packing but diametral pairs leave gaps ≤ 3.1°.
- **Barrier for star/Σ counting (B-FOCAL).** The structures are plane-stars (q, φ, W); one focal point can carry 0.39 (φ = 30°, full W)
  and 0.993 over all offsets: the capacity must be the admissibility of direction sets (diam W ≤ D(φ)) and their cross-compatibility,
  not a count of stars and Σ-spheres.
- **For cex4 (new admissible building blocks):** partial plane-stars (q, φ, W), diam W ≤ D(φ) (P1), capture 0.126–0.169 alone for
  0 < φ < 60° (cap W of diameter D(φ)); combinations untested beyond a failed random search (ps_search.py; random focal points rarely
  compatible).  Not in atoms_search (offsets 0 and 60 only).
- **For open3b (X-dependent fans):** the extremal star is killed completely by one aligned fan: centre v₀ at the hub p (reach of T₀
  from its centre is 75.5° < 120°; the Σ-arcs are centred at −p = −v₀, a vertex of T₁…T₄, and no cone contains a segment through its
  vertex in its relative interior).  So the Haar-average room 2.47 is far from the best fan on the extremal set.
- **Parked trigger:** a first-order union bound for families of 120°-arcs over C^{1,1} surfaces with a constant within factor 1.9 of the
  star (i.e. λ ≤ 0.05 per tube volume, plus a cluster term), or a capacity for the off-sphere stratum.


## 11. The per-axis patch route on the star (NUMERICAL; axis_patch.py, axis_patch_180.out, axis_patch_vor.out)
ub's proposed missing lemma ∫ min(1, c·N_a) da < 2π²/5 is a per-axis union bound over fibre patches.  Its best form,
π(a) ≤ min(1, Σ_P b_P(a)) with the EXACT patch capture probabilities b_P, evaluated on the contact star (axis angle α from the hub, 1° grid,
1,000 rotations per axis, 2,500 chord samples per family; samples under-estimate captures, so all bounds below are biased LOW):
| patch radius δ | 10° | 15° | 20° | 30° | 45° | 60° |
|---|---|---|---|---|---|---|
| overlapping caps (5/2π²)∫min(1,Σ_P b_P) | 1.34 | 1.22 | 1.15 | 1.07 | 0.98 | 0.91 |
| partition (Voronoi tiles of covering radius δ) | 1.23 | 1.08 | 0.98 | 0.79 | 0.71 | 0.59 |
(sampled exact value of the same integral: 0.36; true E = 0.405.)  So the route is NOT barred on the extremal set, but it already spends
≈ 2× the true value there (tiles ≥ 30°, each tile a partial star whose own capture is again a union problem): at axes ≈ 60° from the hub
true π ≈ 0.24 vs tile bound 0.48–0.74 (hub = shared endpoint), at axes ≈ 150° (30° from the Σ-centre) true π ≈ 0.49 vs bound 1.
Only axes within ≈ 20° of −p are exact (π = 1).  Decision: the per-axis route has at most ≈ 1.25× room left for everything else on top
of the star; a working union bound must group chords by shared endpoints and shared midpoints (focal structure, §5).
